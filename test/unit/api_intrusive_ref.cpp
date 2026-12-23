// Intrusive reference ownership tests, independent of Python/nanobind.
#include "ObjCryst/RefinableObj/IntrusiveRef.h"
#include "ObjCryst/ObjCryst/ScatteringPower.h"

#include <atomic>
#include <cstdlib>
#include <functional>
#include <iostream>
#include <thread>
#include <vector>

namespace
{
using ObjCryst::IntrusiveBase;
using ObjCryst::make_ref;
using ObjCryst::ref;

void Check(bool ok, const char* message)
{
   if(!ok)
   {
      std::cerr << message << '\n';
      std::exit(1);
   }
}

struct Tracked : IntrusiveBase
{
   static int destroyed;
   int value=5;
   ~Tracked() override { ++destroyed; }
};
int Tracked::destroyed=0;

// A virtual base whose pointer is not generally equal to the most-derived
// address, as with ScatteringPower, Scatterer, and ScatteringData.
struct Payload { virtual ~Payload() = default; int pad=42; };
struct VirtualTracked : virtual Tracked {};
struct Derived : Payload, VirtualTracked { int more=123; };

void TestNative()
{
   Tracked::destroyed=0;
   auto first=make_ref<Derived>();
   Check(first->ref_count()==1 && first->self_py()==nullptr,"fresh native ref");
   ref<Tracked> base=first;
   ref<const IntrusiveBase> constBase=base;
   Check(first->ref_count()==3,"virtual base retained the same counter");
   Check(base.get()==static_cast<Tracked*>(first.get()),"adjusted base address");
   Check(base->value==5,"base usable");
   ref<Derived> moved=std::move(first);
   Check(!first && moved->ref_count()==3,"move did not retain");
   base=base;
   base=std::move(base);
   base.reset(base.get());
   Check(base->ref_count()==3,"self-assignment and same-pointer reset");
   ref<Tracked> other=std::move(moved);
   Check(!moved && other->ref_count()==3,"converting move adjusts the pointer");
   other=base;
   Check(other->ref_count()==3,"alias assignment did not alter count");
   base.reset();
   other=nullptr;
   Check(constBase->ref_count()==1 && Tracked::destroyed==0,"only last ref owns");
   constBase.reset();
   Check(Tracked::destroyed==1,"virtual deletion exactly once");
   ref<Tracked> empty;
   Check(!empty && empty==nullptr && nullptr==empty,"empty ref semantics");
   ref<Derived> nullDerived;
   ref<Tracked> nullBase=std::move(nullDerived);
   Check(!nullBase,"null virtual-base conversion");

   auto owned=make_ref<Tracked>();
   owned->value=7;
   const Tracked copy(*owned);
   Check(copy.ref_count()==0 && copy.self_py()==nullptr && copy.value==7,
         "native object copy starts a fresh counter");
   Tracked unattached;
   *owned=unattached;
   Check(owned->ref_count()==1 && owned->value==5,"object assignment preserves receiver count");
}

// Exercise integration with an actual class having two levels of virtual
// inheritance, and verify that releasing the last reference invokes its
// ordinary destructor, including existing registry deregistration.
void TestRefinableObj()
{
   using ObjCryst::RefinableObj;
   using ObjCryst::ScatteringPower;
   using ObjCryst::ScatteringPowerAtom;
   const auto before=ObjCryst::gScatteringPowerRegistry.GetNb();
   auto atom=make_ref<ScatteringPowerAtom>("Si","Si",1.0);
   ref<ScatteringPower> power=atom;
   ref<RefinableObj> refinable=power;
   Check(atom->ref_count()==3 && refinable->ref_count()==3,
         "real virtual-base references share the same counter");
   auto copied=make_ref<ScatteringPowerAtom>(*atom);
   Check(copied->ref_count()==1 && atom->ref_count()==3 && copied->GetSymbol()=="Si",
         "real object copy starts a fresh count");
   Check(ObjCryst::gScatteringPowerRegistry.GetNb()==before+2,"both objects registered");
   copied.reset();
   power.reset();
   atom.reset();
   Check(refinable->GetName()=="Si" && refinable->ref_count()==1,
         "actual object still functional through its virtual base");
   refinable.reset();
   Check(ObjCryst::gScatteringPowerRegistry.GetNb()==before,"last ref deregisters actual object");
}

// Mock the opaque Python wrapper's reference count. Its initial reference
// is held by the wrapping caller throughout handoff. These callbacks are
// thread-safe without requiring Python, so the real counter's concurrent
// handoff can be tested independently of a GIL.
struct FakePython
{
   std::atomic<int> count{1};
   // Only populated for deterministic, single-threaded handoff tests.
   std::function<void()> once;
   IntrusiveBase* allocation=nullptr;
};
void IncPython(PyObject* py)
{
   auto& fake=*reinterpret_cast<FakePython*>(py);
   ++fake.count;
   if(fake.once)
   {
      auto action=std::move(fake.once);
      action();
   }
}
void DecPython(PyObject* py)
{
   auto& fake=*reinterpret_cast<FakePython*>(py);
   const auto after=--fake.count;
   Check(after>=0,"Python count underflow");
   if(after==0)
   {
      Check(fake.allocation!=nullptr,"missing mock Python allocation");
      delete fake.allocation;
   }
}
void TestHandoff()
{
   Tracked::destroyed=0;
   ObjCryst::intrusive_init(IncPython,DecPython);
   ObjCryst::intrusive_init(IncPython,DecPython); // same pair is idempotent
   FakePython py;
   auto native=make_ref<Derived>();
   ref<Tracked> base=native;
   auto* raw=native.get();
   py.allocation=raw;
   raw->set_self_py(reinterpret_cast<PyObject*>(&py));
   Check(py.count==3 && raw->ref_count()==0,"all native refs transferred to Python");
   Check(base->self_py()==reinterpret_cast<PyObject*>(&py),"base sees same Python wrapper");
   {
      const Derived copy(*native);
      Check(copy.self_py()==nullptr && copy.ref_count()==0,"copy does not inherit wrapper");
   }
   Check(Tracked::destroyed==1,"copied object destroyed independently");
   ref<Derived> another=native;
   Check(py.count==4,"new C++ refs count directly in Python");
   ref<Derived> moved=std::move(another);
   Check(!another && py.count==4,"move doesn't affect Python count");
   ref<Tracked> movedBase=std::move(moved);
   Check(!moved && py.count==4,"converting move doesn't affect Python count");
   ref<const IntrusiveBase> constBase=base;
   Check(py.count==5,"converting const copy increments Python count");
   base=movedBase;
   base.reset(base.get());
   Check(py.count==5,"alias assignment and reset preserve Python count");
   base.reset();
   native.reset();
   movedBase.reset();
   Check(py.count==2 && Tracked::destroyed==1,"Python and last C++ ref still own the object");
   DecPython(reinterpret_cast<PyObject*>(&py)); // model user releasing wrapper
   Check(py.count==1 && Tracked::destroyed==1,"remaining C++ ref keeps Python object alive");
   constBase.reset(); // the real ref::release callback destroys the allocation synchronously
   Check(py.count==0 && Tracked::destroyed==2,"last C++ ref invokes Python deletion exactly once");
}

// Change the native count from inside the handoff callback, before the CAS.
// This guarantees a retry, independent of the OS thread scheduler. Both
// directions are necessary: add a reference or refund a surplus one.
void TestDeterministicHandoffRetry()
{
   Tracked::destroyed=0;
   {
      auto owner=make_ref<Derived>();
      auto extra=owner;
      FakePython py;
      py.allocation=owner.get();
      py.once=[&]{extra.reset();};
      owner->set_self_py(reinterpret_cast<PyObject*>(&py));
      Check(py.count==2 && !extra,"handoff retry refunded surplus Python ref");
      DecPython(reinterpret_cast<PyObject*>(&py));
      owner.reset();
      Check(py.count==0 && Tracked::destroyed==1,"synchronous last Python ref deletion after refund");
   }
   {
      auto owner=make_ref<Derived>();
      ref<Derived> extra;
      FakePython py;
      py.allocation=owner.get();
      py.once=[&]{extra=owner;};
      owner->set_self_py(reinterpret_cast<PyObject*>(&py));
      Check(py.count==3 && extra,"handoff retry transferred added native ref");
      DecPython(reinterpret_cast<PyObject*>(&py));
      owner.reset();
      Check(py.count==1 && Tracked::destroyed==1,"added C++ ref stays alive");
      extra.reset();
      Check(py.count==0 && Tracked::destroyed==2,"synchronous last Python ref deletion after increase");
   }
}

void TestConcurrentHandoff()
{
   FakePython py;
   auto owner=make_ref<Derived>();
   auto* raw=owner.get();
   py.allocation=raw;
   std::atomic<int> workersReady{0};
   std::atomic<bool> stop{false};
   std::vector<std::thread> workers;
   for(int i=0;i<4;++i)
      workers.emplace_back([&] {
         ref<Tracked> held=owner;
         ++workersReady;
         while(!stop)
         {
            auto copy=held;
            ref<const IntrusiveBase> base=copy;
            Check(base.get()==static_cast<IntrusiveBase*>(raw),"concurrent pointer adjustment");
         }
      });
   while(workersReady!=4) std::this_thread::yield();
   raw->set_self_py(reinterpret_cast<PyObject*>(&py));
   stop=true;
   for(auto& thread:workers) thread.join();
   Check(py.count==2,"concurrent transfer preserved exactly one native ref");
   owner.reset();
   Check(py.count==1,"last C++ ref released to wrapper");
   DecPython(reinterpret_cast<PyObject*>(&py));
   Check(py.count==0,"last mock Python ref released");
}
}

int main()
{
   TestNative();
   TestRefinableObj();
   TestHandoff();
   TestDeterministicHandoffRetry();
   TestConcurrentHandoff();
   return 0;
}
