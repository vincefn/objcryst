# Optional Python intrusive-counter fixture

This standalone test verifies the **production** ObjCryst intrusive counter
and `ref<T>` handle against nanobind before the full pyobjcryst migration. It
is not part of the default native test suite and does not change the main
ObjCryst build dependencies. It compiles the same counter implementation as
`RefinableObj.cpp` into a separate C++14 static library with no Python headers.

The fixture probes native-only lifetime, C++-first and Python-first ownership,
object identity and Python subclasses, ownership removal while another owner
is live, multiple/virtual-inheritance pointer adjustment, and cross-thread
reference updates. All references ultimately use one count: native until
handoff, then Python. It intentionally models a small owner and hierarchy
rather than binding actual crystallographic classes. Passing this fixture is
necessary but not sufficient for the full migration.

## Run (Linux/macOS)

From the repository root, in a Python environment with nanobind 3.x, CMake,
pytest, and a C++17-capable compiler:

```sh
python -m pip install nanobind cmake pytest
cmake -S test/python_intrusive -B build-python-intrusive \
  -DCMAKE_BUILD_TYPE=Debug \
  -Dnanobind_DIR="$(python -m nanobind --cmake_dir)" \
  -DPython_EXECUTABLE="$(python -c 'import sys; print(sys.executable)')"
cmake --build build-python-intrusive --parallel
PYTHONPATH="$PWD/build-python-intrusive" python -m pytest -q test/python_intrusive
```

Using the correct most-derived C++ pointer for the initial wrapper matters
when nanobind's bound ancestry does not reflect virtual C++ inheritance.
`bindings.cpp` demonstrates retrieving the existing Python wrapper directly
if present, otherwise casting to the correctly adjusted known dynamic type.
This test does not claim that generic runtime polymorphic downcasting or
arbitrary interpreter shutdown/worker lifetimes are supported.
