# Powder diffraction profile ownership

`PowderPatternDiffraction::SetProfile()` keeps the profile alive with a `ref<ReflectionProfile>`, and releases the previous one. The profile can be created with `new` or `make_ref<>()`, and cannot be null. `GetProfile()` returns a reference: use a `ref<ReflectionProfile>` to keep the profile after it is replaced, or after the phase is deleted. The copy of a phase has a copy of its profile.

The double-exponential pseudo-Voigt profile (TOF) needs the unit cell to compute `d_hkl`. Both `SetProfile()` and `SetCrystal()` give the `Crystal` of the phase to the profile, with the virtual function `ReflectionProfile::SetUnitCell()`, which the other profiles ignore. The profile has a `weak_ref` to the cell, so it does not keep it alive. A calculation without a cell, or after it was deleted, throws an `ObjCrystException`. Several phases can use the same profile, but not a TOF profile if they have different crystals.

The extracted (Le Bail or Pawley) data also belong to the phase, with a `ref<DiffractionDataSingleCrystal>`. They are kept when the crystal of the phase changes, and then use the new crystal. They are not copied with the phase.

## Python

`PowderPatternDiffraction.SetProfile()` still makes a copy of the given profile, and `GetProfile()` returns the profile which is used.
