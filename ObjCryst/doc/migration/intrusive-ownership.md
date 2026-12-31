# Moving C++ code to the shared reference counter

This guide is for C++ programs which use ObjCryst++ directly. It compares the library before (`master` at `8f972e3`) and after the changes of [issue #107](https://github.com/vincefn/objcryst/issues/107). For Python, see the compatibility report of pyobjcryst.

## In short

- An object lives as long as something uses it. `ref<T>` is the smart pointer which keeps it, and `make_ref<T>()` creates it.
- A `Crystal` keeps its scatterers and scattering powers, a `Molecule` its atoms, a `PowderPattern` its phases. Diffraction data keep their `Crystal`. Optimizers keep what they refine.
- A child does not keep its parent. Asking a child for a deleted parent throws an `ObjCrystException`.
- Never `delete` an object which was given to another one.
- Rebuild everything: the binary interface has changed. The library still needs C++14, and there is no new source file to compile. There is no dependency on Python.

## Before you compile: changes which the compiler does not show

Search your code for these three cases first.

**1. `delete` after a removal deletes twice.**

```cpp
// Before
crystal.RemoveScatterer(atom, false);
delete atom;
```

The first line no longer compiles, but do not correct only this one. `RemoveScatterer(atom)` already deletes the atom if it was the last owner. The same is true for the atoms, bonds and angles of a `Molecule`.

**2. A local variable given to a parent.** `Crystal::AddScatterer()`, `AddScatteringPower()` and `PowderPattern::AddPowderPatternComponent()` cannot recognize a local variable or a class member. They take it, and later try to delete it. Always create these objects with `make_ref` or `new`.

**3. A raw pointer kept after the removal of its object.** It was already dangerous when `del` was true. Keep a `ref` instead.

## Using `ref`

```cpp
#include "ObjCryst/ObjCryst/Crystal.h"
#include "ObjCryst/ObjCryst/Atom.h"
#include "ObjCryst/ObjCryst/ScatteringPower.h"
using namespace ObjCryst;

ObjCryst::ref<Crystal> crystal = make_ref<Crystal>(5., 6., 7., "P1");
auto carbon = make_ref<ScatteringPowerAtom>("C", "C", 1.);
crystal->AddScatteringPower(carbon.get());
crystal->AddScatterer(new Atom(0.1, 0.2, 0.3, "C1", carbon.get()));

Scatterer &borrowed = crystal->GetScatt("C1"); // Valid as long as the crystal keeps it
ObjCryst::ref<Scatterer> kept(&borrowed);      // Valid as long as 'kept' exists

crystal->RemoveScatterer(kept.get());
assert(kept->GetName() == "C1");
assert(!kept->IsInCrystal());
```

- Write `ObjCryst::ref`: the headers of the library use the namespace `std`, which has another `ref`, so `ref` alone is ambiguous with `using namespace ObjCryst`. `make_ref` has no such problem.
- A `ref` made from a raw pointer adds an owner. The conversion must be written: `ref<T>(p)`.
- `new` followed by `Add...()` still works: the parent becomes the only owner.
- `get()`, `*`, `->` and all the `Get...()` functions of the library only lend the object.
- Copies of a `ref` are cheap. A `ref<Crystal>` converts to a `ref<RefinableObj>`. For the opposite, use `ref<Crystal>(dynamic_cast<Crystal*>(object.get()))`.
- `has_owner()` is false for a local variable, a class member, or an object just created with `new`.
- An object must not own another one which owns it, directly or not: neither would be deleted. The library avoids this, as children do not own their parents.

`make_ref` is needed for all classes derived from `IntrusiveBase`: `RefinableObj` and everything derived from it, `RefinablePar`, `Restraint`, `MolAtom`, `MolBond`, `MolBondAngle`, `MolDihedralAngle`, `RigidGroup` and `ZAtom`. `MonteCarloObj` and `LSQNumObj` are not in this list: they can stay local variables, or use `std::unique_ptr`.

## Objects which can no longer be local variables

A local variable is still fine if nothing owns it. A `Crystal` on which you only call functions can stay as it is. This is different if you give the object to one of these functions, which throw an exception for an object without an owner:

| Function | Object |
| --- | --- |
| `ScatteringData::SetCrystal()`, and the constructor of `DiffractionDataSingleCrystal` | the `Crystal` |
| `OptimizationObj::AddRefinableObj()` | the object to optimize |
| `LSQNumObj::SetRefinedObj()` | the object to refine |
| `RefinableObj::AddRestraint()` | the restraint |
| `SpaceGroupExplorer` | the `PowderPatternDiffraction` |
| `PDF::AddPDFPhase()`, `PDFCrystal` | the phase, the `Crystal` |

```cpp
// Before
Crystal crystal(5, 6, 7, "P1");
PowderPattern pattern;
PowderPatternDiffraction *phase = new PowderPatternDiffraction;
phase->SetCrystal(crystal);
pattern.AddPowderPatternComponent(*phase);
MonteCarloObj optimizer("test");
optimizer.AddRefinableObj(pattern);
```

```cpp
#include "ObjCryst/ObjCryst/PowderPattern.h"
#include "ObjCryst/RefinableObj/GlobalOptimObj.h"
using namespace ObjCryst;

auto crystal = make_ref<Crystal>(5., 6., 7., "P1");
auto pattern = make_ref<PowderPattern>();
auto phase = make_ref<PowderPatternDiffraction>();
phase->SetCrystal(*crystal);
pattern->AddPowderPatternComponent(*phase);
MonteCarloObj optimizer("test");
optimizer.AddRefinableObj(*pattern);

crystal = nullptr;  // The phase still keeps the crystal
pattern = nullptr;  // The optimizer still keeps the pattern
assert(phase->GetCrystal().GetSpaceGroup().GetName() == "P 1");
assert(phase->HasParentPowderPattern());
```

## Removed functions

| Before | Now |
| --- | --- |
| `Crystal::RemoveScatterer(s, del)`, `RemoveScatteringPower(p, del)` | one argument; hold a `ref` to keep the object |
| `Molecule::RemoveAtom(a, del)`, same for bonds and angles | one argument; hold a `ref` to keep the object |
| `Molecule::RemoveRigidGroup(g, updateDisplay, del)` | `RemoveRigidGroup(g, updateDisplay)` |
| `Crystal::SetDeleteSubObjInDestructor(b)` | nothing, remove the call. `XMLInput()` always replaces the scattering powers: get them again after reloading a crystal |
| `Molecule::SetDeleteSubObjInDestructor()`, `RefinableObj::SetDeleteRefParInDestructor()` | nothing, remove the call |
| `Molecule::mvAtomBond` (always empty), `Molecule::mClockRestraint` | nothing; use the clocks of the lists, e.g. `GetBondListClock()` |
| `ObjRegistry::DeleteAll()` | release the owners; a registry owns nothing |
| `ReleaseObj()`, `SetReleaseObjHook()` and the `...ReleaseHook` types | `ref` |
| `MonteCarloObj(true)`, for internal use | `MonteCarloObj("", false)`. Its default temperatures and amplitudes are now those of the other optimizers |
| `XMLCrystFileLoadAllObject()` | `XMLCrystFileLoadOwnedObjects()` |
| `CreateCrystalFromCIF(cif)` | `CreateOwnedCrystalsFromCIF()`. The version which fills an existing `Crystal` remains |
| `CreatePowderPatternFromCIF()` | `CreateOwnedPowderPatternsFromCIF()` |
| `CreateSingleCrystalDataFromCIF()` | `CreateOwnedSingleCrystalDataFromCIF()` |
| `LSQNumObj::GetRefinedObjMap()`, to change the map | `SetLSQFuncIndex()`; the `const` version remains |
| `PowderPattern::GetScaleFactor()`, to change the factors | `SetScaleFactor(i, value)`; `GetScaleFactor()` returns a copy |
| `Molecule::GetAtomList()` and other lists, to change them | the `Add...()` and `Remove...()` functions; the `const` versions remain |

Other changes which can stop the compilation:

- `Remove...()`, `FindAtom()` and `FindBond()` of a `Molecule` return `const` iterators, and `RefinableObj::RemoveRestraint()` returns nothing.
- `RigidGroup` contains a `std::set<MolAtom*>` instead of being one. The usual functions remain (`insert`, `erase`, `find`, `size`, iteration), and `GetAtoms()` gives the set.
- Assignment is disabled for `Molecule`, its atoms, bonds and angles, `UnitCell` (so also `Crystal`), `PowderPattern` and `PowderPatternDiffraction`. Copying a `LSQNumObj`, a bond or an angle is disabled. The other copy constructors remain.
- Many protected members are now `ref`, for example `ScatteringData::mpCrystal`. This only matters for derived classes: use `get()` for the pointer.

## Files

The functions which read XML and CIF files now return a `LoadedObjects`, which owns the new objects.

```cpp
// Before
XMLCrystFileLoadAllObject("project.xml");
Crystal &crystal = gCrystalRegistry.GetObj(0); // Deleted by nobody
```

```cpp
#include <fstream>
#include "ObjCryst/ObjCryst/CIF.h"
#include "ObjCryst/ObjCryst/IO.h"
using namespace ObjCryst;

LoadedObjects project = XMLCrystFileLoadOwnedObjects("project.xml");
ObjCryst::ref<Crystal> crystal;
for (const ObjCryst::ref<RefinableObj> &object : project.GetRefinableRoots())
   if (auto *p = dynamic_cast<Crystal*>(object.get())) crystal.reset(p);
std::vector<std::unique_ptr<OptimizationObj>> optimizers = project.TakeOptimizerRoots();
assert(crystal);
assert(optimizers.size() == 1);

std::ifstream file("structure.cif");
CIF cif(file);
LoadedObjects structures = CreateOwnedCrystalsFromCIF(cif, false);
assert(structures.GetRefinableRoots().size() == 1);
```

- Do not ignore the result: the new objects are deleted with it. Copy the `ref` of those you need.
- If an XML file is wrong or truncated, an `ObjCrystException` is thrown and nothing is left.
- The CIF functions give an empty list when there is nothing to read, without an exception.
- An object can refer to another one earlier in the same file. To refer to objects which already exist, give them in the last argument, `approvedRoots`. If several have the same name, the last one is used, as before.
- The new objects **are not in the global registries** (`gCrystalRegistry`, `gPowderPatternRegistry`, `gTopRefinableObjRegistry`...). `XMLCrystFileSaveGlobal()` uses these lists, so it does not save them. To list an object there, use e.g. `gCrystalRegistry.Register(crystal)` and `gTopRefinableObjRegistry.Register(crystal)`; it is removed from the lists when it is deleted. Crystals and patterns made with their usual constructors are still listed automatically, unless the new parameter `regist` is `false`, e.g. `make_ref<Crystal>(false)`.
- Two bugs were fixed on the way: a CIF with several structures now gives one `Crystal` for each, and one with several powder patterns gives different patterns.

## Children and parents

A removed object keeps its own data. What it needs from its parent throws an `ObjCrystException`, except for a `Scatterer`, a `PowderPatternComponent` and the parts of a `Molecule`: as before, these still know their `Crystal`, `PowderPattern` or `Molecule` as long as it exists. `Scatterer::IsInCrystal()` and `PowderPatternComponent::IsInPowderPattern()` tell if the object is in the list of its parent.

| Object | Test | Throws without a parent, or once it is deleted |
| --- | --- | --- |
| `Scatterer` | `HasCrystal()` | `GetCrystal()` |
| `MolAtom`, `MolBond`, `MolBondAngle`, `MolDihedralAngle`, `RigidGroup` | `HasMolecule()` | `GetMolecule()` |
| `PowderPatternComponent` | `HasParentPowderPattern()` | `GetParentPowderPattern()` |
| `ZAtom` | `HasZScatterer()` | `GetZScatterer()` |

- A scatterer or a powder pattern component has one parent. Remove it from the first before adding it to another, otherwise an exception is thrown. The same scattering power can be used by several crystals.
- Atoms, bonds, angles and rigid groups cannot be removed while the molecule is being optimized.
- `PowderPatternDiffraction::SetProfile()` and `SetCrystal()` both give the crystal of the phase to the profile, for the double-exponential pseudo-Voigt profile (TOF) which needs a `UnitCell`. This profile does not keep the cell alive: a calculation without a cell throws. A profile can be shared by several phases, but not this one if they have different crystals.
- The scatterer list of a `Crystal` and the component list of a `PowderPattern` cannot be changed with `Register()` or `DeRegister()`. Use the functions of the parent.
- `RegisterClient()`, `AddSubRefObj()` and the clocks work as before. They own nothing.

A `RefinablePar` can also be kept. If the object which contained its value is deleted, `GetValue()` and `SetValue()` throw an exception, but `GetName()` still works:

```cpp
#include "ObjCryst/ObjCryst/Crystal.h"
using namespace ObjCryst;

auto crystal = make_ref<Crystal>(5., 6., 7., "P1");
ObjCryst::ref<RefinablePar> a(&crystal->GetPar("a"));
assert(a->GetValue() == REAL(5));
crystal = nullptr;
bool refused = false;
try { a->GetValue(); }
catch (const ObjCrystException &) { refused = true; }
assert(refused);
assert(a->GetName() == "a");
```

## Your own classes

A class derived from `RefinableObj` or `Restraint` inherits the counter, and there is normally nothing to add.

**Parameters stored in the class.** Add them with `AddPar()` as before. When the object is deleted, the values of its parameters are no longer available:

```cpp
#include "ObjCryst/RefinableObj/RefinableObj.h"
#include "ObjCryst/RefinableObj/LSQNumObj.h"
using namespace ObjCryst;

class Line : public RefinableObj
{
public:
   Line()
   {
      AddPar(RefinablePar("slope", &mSlope, -10., 10., gpRefParTypeObjCryst,
                          REFPAR_DERIV_STEP_ABSOLUTE, false));
   }
private:
   REAL mSlope = 1;
};

auto line = make_ref<Line>();
LSQNumObj lsq;
lsq.SetRefinedObj(*line);
```

If a value is deleted or moved in memory while the object still exists, for example when a vector is resized, call `InvalidateValue()` for its parameter before.

If the destructor of your class deletes other objects which can use its parameters, call `mWeakRefSource.Expire()` first, as in `Crystal`.

A `RefinablePar` can be copied, but no longer assigned to another one with `=`.

A parameter can also have its own value, which exists as long as the parameter or one of its copies: use the constructor with a `REAL` instead of a `REAL*`, e.g. `make_ref<RefinablePar>("x", 0.5, 0., 1., gpRefParTypeObjCryst)`.

**Members which are themselves counted objects.** If a member can be used from outside, make it a `ref` created with `make_ref`, as for `PowderPattern::mRadiation`. A member stored by value is never kept by an optimizer, and cannot be used from Python.

Other rules:

- Copying an object starts a new counter, so the default copy constructor is correct. Copying a `ref` member shares its object: create a new one if you need an independent copy.
- `PowderPatternComponent::SetParentPowderPattern()` is no longer pure virtual. If you override it, call the version of the base class.
- Do not keep a `ref` to a parent, or neither will be deleted.

## Threads

The counter can be changed from several threads, but the objects are not protected. The last `ref` deletes the object in its own thread, so do not release a last `ref` from a thread if the object has a window.

## Programs which keep a project

Before, an object could survive only because it was in a global registry. Now the program must own its top-level objects, for example with a `std::vector<ref<RefinableObj>>`, and release them before the end of `main()`: optimizers and data first, then crystals. `Fox/src/FoxProject.h` is a complete example, with loading, replacement and closing.

## How to check the result

1. Compile, and correct the errors with the table of removed functions.
2. Search for the three cases at the top of this guide, and for `delete`.
3. Run with the address sanitizer (`-fsanitize=address`). It finds local variables given to a parent, and double deletions.
4. Search for leaks with LeakSanitizer on Linux, or `leaks --atExit -- program` on macOS.

Do not define `NDEBUG` for these tests: the destructor then checks that no `ref` is left.
