// Optional integration test: actual ObjCryst counter and handle plus nanobind.
#include <nanobind/nanobind.h>
#include "ObjCryst/RefinableObj/IntrusiveRef.h"
#include <thread>
#include <cassert>
#include <utility>
#include <atomic>
namespace nb = nanobind;
using ObjCryst::IntrusiveBase;
using ObjCryst::ref;

static std::atomic<int> alive{0};
struct Base : IntrusiveBase {
    int value = 123;
    Base() { ++alive; }
    Base(const Base& b) : IntrusiveBase(b), value(b.value) { ++alive; }
    virtual ~Base() { assert(ref_count()==0); --alive; }
    virtual int read() const { return value; }
};
struct Side { virtual ~Side() = default; int pad = 456; };
struct Disconnected : Side, virtual Base {
    int read() const override { return 789; }
};
struct Leaf : virtual Disconnected {
    int read() const override { return 987; }
};
struct Owner {
    ref<Base> owned;
    void set(Base* p) { owned.reset(p); }
    void clear() { owned.reset(); }
};
static nb::object wrap(Base* p) {
    if(!p) return nb::none();
    // The calling Owner already retains p. Casting an unadjusted virtual
    // base pointer to a dynamic type in nanobind would be unsafe.
    if(auto* py = p->self_py()) return nb::borrow<nb::object>(py);
    if(auto* d = dynamic_cast<Leaf*>(p)) return nb::cast(d, nb::rv_policy::take_ownership);
    if(auto* d = dynamic_cast<Disconnected*>(p)) return nb::cast(d, nb::rv_policy::take_ownership);
    return nb::cast(p, nb::rv_policy::take_ownership);
}
template<typename T> nb::intrusive_ptr<T> holder() {
    return nb::intrusive_ptr<T>([](T* p,PyObject* obj) noexcept { p->set_self_py(obj); });
}
static Base* from_python(nb::handle p) {
    if(p.is_none()) return nullptr;
    if(nb::isinstance<Base>(p)) return nb::cast<Base*>(p);
    if(nb::isinstance<Disconnected>(p)) return nb::cast<Disconnected*>(p);
    return nb::cast<Leaf*>(p);
}
NB_MODULE(intrusive_fixture,m) {
    ObjCryst::intrusive_init([](PyObject* p) noexcept {
        nb::gil_scoped_acquire g;
        Py_INCREF(p);
    },[](PyObject* p) noexcept {
        nb::gil_scoped_acquire g;
        Py_DECREF(p);
    });
    nb::class_<Base>(m,"Base",holder<Base>(),nb::is_weak_referenceable())
        .def(nb::init<>()).def("read",&Base::read).def("native_count",&Base::ref_count);
    nb::class_<Disconnected>(m,"Disconnected",holder<Disconnected>(),nb::is_weak_referenceable())
        .def(nb::init<>()).def("read",&Disconnected::read)
        .def("native_count",[](Disconnected& p){return p.ref_count();});
    nb::class_<Leaf>(m,"Leaf",holder<Leaf>(),nb::is_weak_referenceable())
        .def(nb::init<>()).def("read",&Leaf::read)
        .def("native_count",[](Leaf& p){return p.ref_count();})
        .def("adjusted",[](Leaf& p){return static_cast<void*>(&p) != static_cast<void*>(static_cast<Base*>(&p));});
    nb::class_<Owner>(m,"Owner")
        .def(nb::init<>()).def("set",[](Owner& o, nb::object p){o.set(from_python(p));})
        .def("new_native",[](Owner& o){o.owned=ObjCryst::make_ref<Leaf>();})
        .def("clear",&Owner::clear)
        .def("native_count",[](Owner& o){return o.owned.get()->ref_count();})
        .def("get",[](Owner& o){return wrap(o.owned.get());})
        .def("worker_roundtrip",[](Owner& o) {
            nb::gil_scoped_release release;
            std::thread t([&]{
                for(int i=0;i<1000;++i) {
                    ref<Base> r(o.owned);
                    assert(r.get()->read()==987);
                }
            });
            t.join();
        });
    m.def("alive",[]{return (int)alive;});
    m.def("native_only",[]{
        ref<Base> base=ObjCryst::make_ref<Leaf>();
        assert(base.get()->ref_count()==1);
        ref<Base> next(base);
        assert(base.get()->ref_count()==2);
    });
}
