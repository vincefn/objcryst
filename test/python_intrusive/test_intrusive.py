import gc
import sys
import weakref
import intrusive_fixture as p

def test_native_only():
    p.native_only()
    assert p.alive() == 0

def test_native_to_python():
    o = p.Owner()
    o.new_native()
    assert o.native_count() == 1
    assert p.alive() == 1
    q = o.get()                 # transitions C++ count to Python count
    assert q.adjusted()         # offset from virtual base
    assert q.native_count() == 0
    assert q.read() == 987
    assert sys.getrefcount(q) >= 3  # our q, owner C++ ref, getrefcount arg
    assert o.get() is q
    w = weakref.ref(q)
    del q
    gc.collect()
    assert w() is not None
    o.worker_roundtrip()       # thread copies/releases through Python refs
    assert o.get().read() == 987
    o.clear()                  # last count release destroys Python wrapper/object
    gc.collect()
    assert p.alive() == 0
    assert w() is None

def test_python_to_native():
    o = p.Owner()
    q = p.Leaf()               # wrapper allocated using nanobind placement-new
    assert q.adjusted()
    assert q.native_count() == 0
    o.set(q)
    assert sys.getrefcount(q) >= 3
    assert o.get() is q
    w = weakref.ref(q)
    del q
    gc.collect()
    assert w() is not None
    o.clear()
    gc.collect()
    assert w() is None
    assert p.alive() == 0

def test_owner_removed_first():
    o = p.Owner()
    o.new_native()
    q = o.get()
    o.clear()
    del o
    gc.collect()
    assert p.alive() == 1
    assert q.read() == 987
    del q
    gc.collect()
    assert p.alive() == 0


def test_python_subclass_identity():
    class UserLeaf(p.Leaf):
        pass

    owner = p.Owner()
    q = UserLeaf()
    q.marker = "Python state survives C++ ownership"
    owner.set(q)
    w = weakref.ref(q)
    del q
    gc.collect()
    assert owner.get() is w()
    assert owner.get().marker == "Python state survives C++ ownership"
    owner.clear()
    gc.collect()
    assert w() is None
    assert p.alive() == 0
