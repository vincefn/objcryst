// Extended unit tests for the ScatteringData and DiffractionDataSingleCrystal classes.
// Ground-truth regression checks are included here for radiation types
// exercised via single-crystal simulation (X-ray, neutron).
#include <iostream>
#include <string>

#include "ObjCryst/ObjCryst/Crystal.h"
#include "ObjCryst/ObjCryst/DiffractionDataSingleCrystal.h"

#include "test_common.h"

using namespace objcryst_test;

namespace
{

void TestSingleCrystalHeapRadiation()
{
   using namespace ObjCryst;
   ObjCryst::ref<Radiation> radiation;
   {
      auto data=make_ref<DiffractionDataSingleCrystal>(false);
      radiation=&data->GetRadiation();
      Check(radiation->ref_count()==2,"Single crystal data and caller should own its radiation");
      radiation->SetWavelength(1.85);
      CheckNearAbs(data->GetRadiation().GetWavelength()(0),1.85,1e-6,
                   "Retained radiation should reflect changes from either owner");
   }
   Check(radiation->ref_count()==1,"Single crystal radiation should survive data destruction");
   radiation->SetRadiationType(RAD_NEUTRON);
   Check(radiation->GetRadiationType()==RAD_NEUTRON,"Detached radiation remains editable");
}

void TestRadiationParameterLifetime()
{
   using namespace ObjCryst;
   auto radiation=make_ref<Radiation>();
   ObjCryst::ref<RefinablePar> wavelength(&radiation->GetPar("Wavelength"));
   const REAL* const storage=wavelength->GetPointer();

   radiation->SetWavelength("Cu");
   Check(radiation->GetWavelengthType()==WAVELENGTH_ALPHA12,"Cu enables the wavelength doublet");
   CheckNearAbs(wavelength->GetValue(),radiation->GetWavelength()(0),1e-6,
                "The retained wavelength tracks the weighted doublet");
   Radiation source(RAD_NEUTRON,1.85);
   *radiation=source;
   Check(wavelength->GetPointer()==storage,"Wavelength assignment preserves the parameter's address");
   CheckNearAbs(wavelength->GetValue(),1.85,1e-6,"The retained wavelength tracks assignment");
   radiation->SetWavelength(1.54);
   Check(wavelength->GetPointer()==storage,"Changing the wavelength preserves the parameter's address");
   CheckNearAbs(wavelength->GetValue(),1.54,1e-6,"The retained wavelength tracks scalar updates");

   radiation.reset();
   Check(wavelength->GetPointer()==nullptr,"Retained wavelength expires when Radiation is destroyed");
   bool rejected=false;
   try { wavelength->SetValue(1.85); }
   catch(const ObjCrystException&) { rejected=true; }
   Check(rejected,"A retained wavelength cannot write through an expired owner");
}

void TestScatteringDataAndSingleCrystal()
{
   using namespace ObjCryst;
   Crystal c = MakePbso4Crystal();
   DiffractionDataSingleCrystal sc(c, false);
   sc.SetRadiationType(RAD_XRAY);
   sc.SetWavelength(1.54056);
   sc.GenHKLFullSpace2(0.35, true);
   Check(sc.GetNbRefl() > 50, "Single-crystal reflection generation failed");
   Check(sc.GetH().numElements() == sc.GetNbRefl(), "H array size mismatch");
   Check(sc.GetK().numElements() == sc.GetNbRefl(), "K array size mismatch");
   Check(sc.GetL().numElements() == sc.GetNbRefl(), "L array size mismatch");
   Check(sc.GetSinThetaOverLambda().numElements() == sc.GetNbRefl(), "sin(theta)/lambda array size mismatch");
   Check(sc.GetTheta().numElements() == sc.GetNbRefl(), "theta array size mismatch");
   Check(sc.GetFhklCalcSq().max() > 0, "Calculated |F|^2 should have positive values");
}

void TestScatteringDataRadiationTypes()
{
   using namespace ObjCryst;
   // X-rays: form factors decrease with sin(theta)/lambda, so |F(000)| should
   // exceed |F| at higher scattering angle for the same reflection family.
   Crystal cx = MakePbso4Crystal();
   DiffractionDataSingleCrystal scX(cx, false);
   scX.SetRadiationType(RAD_XRAY);
   scX.SetWavelength(1.54056);
   scX.GenHKLFullSpace2(0.35, true);
   Check(scX.GetRadiationType() == RAD_XRAY, "Radiation type should be RAD_XRAY");

   // Neutrons: scattering lengths are essentially independent of scattering angle,
   // and can be negative for some elements - just check the simulation runs and
   // produces finite, non-trivial intensities.
   Crystal cn = MakePbso4Crystal();
   DiffractionDataSingleCrystal scN(cn, false);
   scN.SetRadiationType(RAD_NEUTRON);
   scN.SetWavelength(1.54056);
   scN.GenHKLFullSpace2(0.35, true);
   Check(scN.GetRadiationType() == RAD_NEUTRON, "Radiation type should be RAD_NEUTRON");
   Check(scN.GetFhklCalcSq().max() > 0, "Neutron |F|^2 should have positive values");

   // Electrons: exercised mainly to confirm the radiation type is accepted end-to-end.
   Crystal ce = MakePbso4Crystal();
   DiffractionDataSingleCrystal scE(ce, false);
   scE.SetRadiationType(RAD_ELECTRON);
   scE.SetWavelength(0.025);
   scE.GenHKLFullSpace2(0.35, true);
   Check(scE.GetRadiationType() == RAD_ELECTRON, "Radiation type should be RAD_ELECTRON");
   Check(scE.GetNbRefl() > 0, "Electron diffraction reflection generation failed");
}

void TestDiffractionDataSingleCrystalObservedData()
{
   using namespace ObjCryst;
   Crystal c = MakePbso4Crystal();
   DiffractionDataSingleCrystal sc(c, false);
   sc.SetRadiationType(RAD_XRAY);
   sc.SetWavelength(1.54056);
   sc.GenHKLFullSpace2(0.35, true);

   sc.SetIobsToIcalc();
   Check(sc.GetIobs().numElements() == sc.GetNbRefl(), "Iobs array size mismatch after SetIobsToIcalc");
   CheckNearAbsRel(sc.GetIobs()(0), sc.GetIcalc()(0), 1e-6, 1e-8,
                   "SetIobsToIcalc should make Iobs match Icalc");

   CrystVector_REAL sigma(sc.GetNbRefl());
   sigma = 1.0;
   sc.SetSigma(sigma);
   Check(sc.GetSigma().numElements() == sc.GetNbRefl(), "Sigma array size mismatch");

   CrystVector_REAL weight(sc.GetNbRefl());
   weight = 1.0;
   sc.SetWeight(weight);
   Check(sc.GetWeight().numElements() == sc.GetNbRefl(), "Weight array size mismatch");
}

void TestSingleCrystalGroundTruthXray()
{
   CompareSingleCrystalSimulationToGroundTruth(ObjCryst::RAD_XRAY, 1.54056f,
                                               "../../test/data/ground_truth/singlecrystal_xray_pbso4.txt", 1e-2f, 1e-5f);
}

void TestSingleCrystalGroundTruthNeutron()
{
   CompareSingleCrystalSimulationToGroundTruth(ObjCryst::RAD_NEUTRON, 1.54056f,
                                               "../../test/data/ground_truth/singlecrystal_neutron_pbso4.txt", 1e-2f, 1e-5f);
}

// Regression helper for the single-crystal simulate workflow used by
// WXDiffractionSingleCrystal::OnMenuSimulate.
//
// This covers the exact state that matters for the old Show Graph crash:
// generate HKLs, populate simulated observations via SetIobsToIcalc(), then
// verify that observed and calculated intensities stay identical and that the
// residual statistics collapse to zero. Using groupChoice=0 exercises the same
// ungrouped path as the former TestSingleCrystalSimulateThenShowGraph, so that
// dedicated test was fully redundant.
void TestSingleCrystalSimulateGrouped(const int groupChoice, const char* const label)
{
   using namespace ObjCryst;
   Crystal c = MakePbso4Crystal();
   DiffractionDataSingleCrystal sc(c, false);
   sc.SetRadiationType(RAD_XRAY);
   sc.SetWavelength(1.54056);
   sc.GetOption("Group Reflections").SetChoice(groupChoice);

   sc.GenHKLFullSpace(50.0 * DEG2RAD, false);
   Check(sc.GetNbRefl() > 0, "GenHKLFullSpace produced no reflections");
   sc.SetIobsToIcalc();

   const long nbCalc = sc.GetIcalc().numElements();
   Check(nbCalc > 0, "GetIcalc() is empty after grouped simulation");
   Check(sc.GetIobs().numElements() == nbCalc,
         "GetIobs() size differs from GetIcalc() after grouped simulation");
   for(long i = 0; i < nbCalc; ++i)
   {
      CheckNearAbsRel(sc.GetIobs()(i), sc.GetIcalc()(i), 1e-6, 1e-8,
                      std::string(label) + ": Iobs should match Icalc after SetIobsToIcalc");
   }

   const REAL chi2 = sc.GetChi2();
   const REAL r = sc.GetR();
   const REAL rw = sc.GetRw();
   CheckNearAbsRel(chi2, 0, 1e-5, 1e-7, std::string(label) + ": Chi2 should be zero");
   CheckNearAbsRel(r, 0, 1e-5, 1e-7, std::string(label) + ": R should be zero");
   CheckNearAbsRel(rw, 0, 1e-5, 1e-7, std::string(label) + ": Rw should be zero");
}

void TestSingleCrystalSimulateUngrouped()
{
   TestSingleCrystalSimulateGrouped(0, "ungrouped simulation");
}

void TestSingleCrystalSimulateGroupedEquallySpaced()
{
   TestSingleCrystalSimulateGrouped(1, "equally-spaced grouping");
}

void TestSingleCrystalSimulateGroupedUserData()
{
   TestSingleCrystalSimulateGrouped(2, "user-data grouping");
}

} // namespace

int main(int argc, char* argv[])
{
   if(argc != 2)
   {
      std::cerr << "Usage: api_scattering <test-case>" << std::endl;
      return 2;
   }

   const std::string testName = argv[1];

   if(testName == "singlecrystal-heap-radiation") TestSingleCrystalHeapRadiation();
   else if(testName == "radiation-parameter-lifetime") TestRadiationParameterLifetime();
   else if(testName == "scatteringdata-singlecrystal") TestScatteringDataAndSingleCrystal();
   else if(testName == "scatteringdata-radiation-types") TestScatteringDataRadiationTypes();
   else if(testName == "diffractiondata-observed") TestDiffractionDataSingleCrystalObservedData();
   else if(testName == "singlecrystal-groundtruth-xray") TestSingleCrystalGroundTruthXray();
   else if(testName == "singlecrystal-groundtruth-neutron") TestSingleCrystalGroundTruthNeutron();
   else if(testName == "singlecrystal-simulate-ungrouped") TestSingleCrystalSimulateUngrouped();
   else if(testName == "singlecrystal-simulate-grouped-equal") TestSingleCrystalSimulateGroupedEquallySpaced();
   else if(testName == "singlecrystal-simulate-grouped-user") TestSingleCrystalSimulateGroupedUserData();
   else
   {
      std::cerr << "Unknown test case: " << testName << std::endl;
      return 2;
   }

   return 0;
}
