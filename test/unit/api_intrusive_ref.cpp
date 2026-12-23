// Intrusive reference ownership tests, independent of Python/nanobind.
#include "ObjCryst/RefinableObj/IntrusiveRef.h"
#include "ObjCryst/ObjCryst/ScatteringPower.h"

#include <atomic>
#include <cstdlib>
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
};
void IncPython(PyObject* py)
{
   ++reinterpret_cast<FakePython*>(py)->count;
}
void DecPython(PyObject* py)
{
   Check(--reinterpret_cast<FakePython*>(py)->count>=1,"Python count underflow");
}
void TestHandoff()
{
   Tracked::destroyed=0;
   ObjCryst::intrusive_init(IncPython,DecPython);
   FakePython py;
   auto native=make_ref<Derived>();
   ref<Tracked> base=native;
   auto* raw=native.get();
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
   base.reset();
   native.reset();
   another.reset();
   Check(py.count==1 && Tracked::destroyed==1,"Python still owns the object");
   // Model the Python destructor after releasing the wrapper's last ref.
   delete raw;
   Check(Tracked::destroyed==2,"Python destroys the original object exactly once");
}

void TestConcurrentHandoff()
{
   FakePython py;
   auto owner=make_ref<Derived>();
   auto* raw=owner.get();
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
   delete raw;
}
}

int main()
{
   TestNative();
   TestRefinableObj();
   TestHandoff();
   TestConcurrentHandoff();
   return 0;
}
