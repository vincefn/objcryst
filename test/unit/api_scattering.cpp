// Extended unit tests for the ScatteringData and DiffractionDataSingleCrystal classes.
// Ground-truth regression checks are included here for radiation types
// exercised via single-crystal simulation (X-ray, neutron).
#include <cstdio>
#include <fstream>
#include <iostream>
#include <sstream>
#include <string>

#include "ObjCryst/ObjCryst/Crystal.h"
#include "ObjCryst/ObjCryst/DiffractionDataSingleCrystal.h"
#include "ObjCryst/ObjCryst/IO.h"
#include "ObjCryst/RefinableObj/IO.h"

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

std::string SaveXML(const ObjCryst::DiffractionDataSingleCrystal& sc)
{
   std::ostringstream os;
   os.imbue(std::locale::classic());
   sc.XMLOutput(os);
   return os.str();
}

void LoadXML(ObjCryst::DiffractionDataSingleCrystal& sc, const std::string& xml)
{
   std::istringstream is(xml);
   is.imbue(std::locale::classic());
   ObjCryst::XMLCrystTag tag(is);
   sc.XMLInput(is, tag);
}

/// Set nb reflections (0 0 1), (0 0 2)... with different intensities, sigmas and weights
void SetTestReflections(ObjCryst::DiffractionDataSingleCrystal& sc, const long nb)
{
   CrystVector_long h(nb), k(nb), l(nb);
   CrystVector_REAL iobs(nb), sigma(nb), weight(nb);
   h = 0;
   k = 0;
   for(long i = 0; i < nb; ++i)
   {
      l(i) = i + 1;
      iobs(i) = 10 + i;
      sigma(i) = 1 + 0.5 * i;
      weight(i) = 2 + 0.25 * i;
   }
   sc.SetHklIobs(h, k, l, iobs, sigma);
   sc.SetWeight(weight);
}

// Lists without any reflection are written when no data was imported. Reading
// them used to never return (list) or throw an exception (grouped list).
void TestSingleCrystalXMLEmptyList()
{
   using namespace ObjCryst;
   Crystal c = MakePbso4Crystal();
   c.SetName("xml-empty-list");
   for(int groupChoice = 0; groupChoice < 3; ++groupChoice)
   {
      DiffractionDataSingleCrystal sc(c, false);
      sc.GetOption("Group Reflections").SetChoice(groupChoice);
      const std::string xml = SaveXML(sc);

      // Load in a new object, and in one which already has reflections
      for(long nb = 0; nb < 6; nb += 5)
      {
         DiffractionDataSingleCrystal sc2(c, false);
         if(nb > 0) SetTestReflections(sc2, nb);
         LoadXML(sc2, xml);
         Check(sc2.GetNbRefl() == 0, "Empty XML list should give 0 reflections");
         Check(sc2.GetH().numElements() == 0, "Empty XML list: H should be empty");
         Check(sc2.GetIobs().numElements() == 0, "Empty XML list: Iobs should be empty");
         Check(sc2.GetChi2() == 0, "Empty XML list: Chi2 should be zero");
         Check(SaveXML(sc2) == xml, "Empty XML list: different output after loading");
         // The object must still be usable
         sc2.GetOption("Group Reflections").SetChoice(0);
         SetTestReflections(sc2, 3);
         Check(sc2.GetIcalc().numElements() == 3, "Cannot set reflections after loading an empty XML list");
      }
   }
}

void TestSingleCrystalXMLList()
{
   using namespace ObjCryst;
   Crystal c = MakePbso4Crystal();
   c.SetName("xml-list");
   // Arrays are enlarged every 100 reflections when loading
   const long vNb[] = {1, 2, 99, 100, 101, 200};
   for(const long nb : vNb)
   {
      DiffractionDataSingleCrystal sc(c, false);
      SetTestReflections(sc, nb);
      DiffractionDataSingleCrystal sc2(c, false);
      LoadXML(sc2, SaveXML(sc));
      Check(sc2.GetNbRefl() == nb, "Wrong number of reflections loaded from XML");
      for(long i = 0; i < nb; ++i)
      {
         Check((sc2.GetH()(i) == 0) && (sc2.GetK()(i) == 0) && (sc2.GetL()(i) == i + 1), "Wrong HKL loaded from XML");
         CheckNearAbsRel(sc2.GetIobs()(i), 10 + i, 1e-4, 1e-5, "Wrong Iobs loaded from XML");
         CheckNearAbsRel(sc2.GetSigma()(i), 1 + 0.5 * i, 1e-4, 1e-5, "Wrong sigma loaded from XML");
         CheckNearAbsRel(sc2.GetWeight()(i), 2 + 0.25 * i, 1e-4, 1e-5, "Wrong weight loaded from XML");
      }
   }
   // Grouped reflections, including a group without any reflection, which is ignored
   DiffractionDataSingleCrystal sc(c, false);
   sc.GetOption("Group Reflections").SetChoice(2);
   std::string xml = SaveXML(sc);
   const std::string endTag = "</HKLIobsSigmaWeightGROUPList>";
   Check(xml.find(endTag) != std::string::npos, "No grouped reflection list in XML output");
   xml.insert(xml.find(endTag),
              "<HKLGroup Iobs=\"5\" IobsSigma=\"1\" Weight=\"1\">\n 0 0 1\n 0 0 -1\n</HKLGroup>\n"
              "<HKLGroup Iobs=\"6\" IobsSigma=\"1\" Weight=\"1\">\n</HKLGroup>\n"
              "<HKLGroup Iobs=\"7\" IobsSigma=\"1\" Weight=\"1\">\n 0 0 2\n</HKLGroup>\n");
   LoadXML(sc, xml);
   Check(sc.GetNbRefl() == 3, "Wrong number of grouped reflections loaded from XML");
   xml = SaveXML(sc);
   Check(xml.find("Iobs=\"5\"") != std::string::npos, "First group missing");
   Check(xml.find("Iobs=\"6\"") == std::string::npos, "Empty group should be ignored");
   Check(xml.find("Iobs=\"7\"") != std::string::npos, "Last group missing");
}

// Groups which are not separated in sin(theta)/lambda, so that sorting the
// reflections mixes them: this used to write outside the array of group limits.
void TestSingleCrystalXMLInterleavedGroups()
{
   using namespace ObjCryst;
   Crystal c = MakePbso4Crystal();
   c.SetName("xml-interleaved-groups");
   DiffractionDataSingleCrystal sc(c, false);
   sc.GetOption("Group Reflections").SetChoice(2);
   std::string xml = SaveXML(sc);
   // Reflection (0 0 l) belongs to group l%nbGroup, with Iobs=10+group
   const long nbGroup = 7, nbRefl = 40;
   std::ostringstream groups;
   for(long g = nbGroup - 1; g >= 0; --g)
   {
      groups << "<HKLGroup Iobs=\"" << 10 + g << "\" IobsSigma=\"" << 1 + g << "\" Weight=\"" << 2 + g << "\">\n";
      for(long l = 1; l <= nbRefl; ++l)
         if(l % nbGroup == g) groups << " 0 0 " << l << " \n";
      groups << "</HKLGroup>\n";
   }
   xml.insert(xml.find("</HKLIobsSigmaWeightGROUPList>"), groups.str());

   // The second time, load what was saved after the first
   for(int pass = 0; pass < 2; ++pass)
   {
      DiffractionDataSingleCrystal sc2(c, false);
      LoadXML(sc2, xml);
      Check(sc2.GetNbRefl() == nbRefl, "Interleaved groups: wrong number of reflections");
      REAL sum = 0;
      for(long i = 0; i < nbRefl; ++i) sum += sc2.GetIobs()(i);
      CheckNearAbsRel(sum, 10 * nbGroup + nbGroup * (nbGroup - 1) / 2, 1e-3, 1e-5,
                      "Interleaved groups: sum of Iobs should be the sum over the groups");
      Check(sc2.GetChi2() >= 0, "Interleaved groups: invalid Chi2");

      xml = SaveXML(sc2);
      std::istringstream is(xml.substr(xml.find("<HKLIobsSigmaWeightGROUPList>")));
      XMLCrystTag list(is);
      std::vector<bool> vFound(nbRefl + 1, false);
      for(long i = 0; i < nbGroup; ++i)
      {
         XMLCrystTag tag(is);
         Check((tag.GetName() == "HKLGroup") && !tag.IsEndTag(), "Interleaved groups: group missing");
         const long g = std::atol(tag.GetAttributeValue(0).c_str()) - 10;
         Check((g >= 0) && (g < nbGroup), "Interleaved groups: wrong Iobs");
         Check(std::atol(tag.GetAttributeValue(1).c_str()) == 1 + g, "Interleaved groups: wrong sigma");
         Check(std::atol(tag.GetAttributeValue(2).c_str()) == 2 + g, "Interleaved groups: wrong weight");
         long nb = 0;
         while((is >> std::ws).peek() != '<')
         {
            long h, k, l;
            is >> h >> k >> l;
            Check(is.good() && (h == 0) && (k == 0) && (l > 0) && (l <= nbRefl), "Interleaved groups: wrong HKL");
            Check((l % nbGroup == g) && !vFound[l], "Interleaved groups: reflection in the wrong group");
            vFound[l] = true;
            ++nb;
         }
         XMLCrystTag endTag(is);
         Check(nb == (nbRefl / nbGroup) + ((g > 0) && (g <= nbRefl % nbGroup) ? 1 : 0),
               "Interleaved groups: wrong number of reflections in a group");
      }
      XMLCrystTag endList(is);
      Check(endList.GetName() == "HKLIobsSigmaWeightGROUPList", "Interleaved groups: too many groups");
   }
}

// Load 12 reflections in 3 groups
void LoadTestGroups(ObjCryst::DiffractionDataSingleCrystal& sc)
{
   ObjCryst::DiffractionDataSingleCrystal sc0(sc.GetCrystal(), false);
   sc0.GetOption("Group Reflections").SetChoice(2);
   std::string xml = SaveXML(sc0);
   std::ostringstream groups;
   for(long g = 0; g < 3; ++g)
   {
      groups << "<HKLGroup Iobs=\"" << 10 + g << "\" IobsSigma=\"1\" Weight=\"1\">\n";
      for(long l = 1; l <= 4; ++l) groups << " 0 0 " << 4 * g + l << " \n";
      groups << "</HKLGroup>\n";
   }
   xml.insert(xml.find("</HKLIobsSigmaWeightGROUPList>"), groups.str());
   LoadXML(sc, xml);
   Check(sc.GetNbRefl() == 12, "Wrong number of grouped reflections");
}

long CountGroups(const std::string& xml)
{
   long nb = 0;
   for(std::size_t p = xml.find("<HKLGroup "); p != std::string::npos; p = xml.find("<HKLGroup ", p + 1)) ++nb;
   return nb;
}

// Ungrouped reflections replacing user groups: each one must be in its own group
void TestSingleCrystalReplaceGroups()
{
   using namespace ObjCryst;
   Crystal c = MakePbso4Crystal();
   c.SetName("replace-groups");
   // Fewer, as many, and more reflections than before
   const long vNb[] = {3, 12, 40};
   for(const long nb : vNb)
   {
      DiffractionDataSingleCrystal sc(c, false);
      LoadTestGroups(sc);
      SetTestReflections(sc, nb);
      Check(sc.GetNbRefl() == nb, "Replace groups: wrong number of reflections");
      Check(sc.GetIcalc().numElements() == nb, "Replace groups: wrong number of Icalc");
      Check(sc.GetChi2() >= 0, "Replace groups: invalid Chi2");
      std::string xml = SaveXML(sc);
      Check(CountGroups(xml) == nb, "Replace groups: there should be one group per reflection");
      Check(xml.find("Iobs=\"10\" IobsSigma=\"1\" Weight=\"1\"") != std::string::npos, "Replace groups: wrong first group");

      // Same from an ungrouped XML list, which has weights
      DiffractionDataSingleCrystal ungrouped(c, false), sc2(c, false);
      SetTestReflections(ungrouped, nb);
      LoadTestGroups(sc2);
      xml = SaveXML(ungrouped);
      // This option is removed from objects with user groups
      const std::size_t opt = xml.find("<Option Name=\"Group Reflections\"");
      Check(opt != std::string::npos, "Replace groups: missing option in XML");
      xml.erase(opt, xml.find(">", opt) + 1 - opt);
      LoadXML(sc2, xml);
      xml = SaveXML(sc2);
      Check((sc2.GetNbRefl() == nb) && (CountGroups(xml) == nb), "Replace groups: wrong groups from XML list");
      Check(xml.find("Iobs=\"10\" IobsSigma=\"1\" Weight=\"2\"") != std::string::npos, "Replace groups: wrong weight from XML list");
   }
   {// Simulated intensities, after computing Icalc for the groups
      DiffractionDataSingleCrystal sc(c, false);
      LoadTestGroups(sc);
      sc.GetChi2();
      sc.SetIobsToIcalc();
      Check(sc.GetIcalc().numElements() == 12, "Replace groups: wrong number of simulated Icalc");
      sc.FitScaleFactorForRw();
      Check(sc.GetRw() < 1e-3, "Replace groups: Rw should be 0 for simulated intensities");
   }
   {// The (0,0,0) reflection is removed when sorting
      DiffractionDataSingleCrystal sc(c, false);
      LoadTestGroups(sc);
      CrystVector_long h(4), k(4), l(4);
      CrystVector_REAL iobs(4), sigma(4);
      h = 0;
      k = 0;
      for(long i = 0; i < 4; ++i) l(i) = i;
      iobs = 10;
      sigma = 1;
      sc.SetHklIobs(h, k, l, iobs, sigma);
      Check(sc.GetIcalc().numElements() == 3, "Replace groups: wrong number of Icalc without (0,0,0)");
      Check(CountGroups(SaveXML(sc)) == 3, "Replace groups: wrong number of groups without (0,0,0)");
   }
}

// The last reflections of the file do not have an intensity, so they are not in a group
void TestSingleCrystalImportIncompleteGroup()
{
   using namespace ObjCryst;
   Crystal c = MakePbso4Crystal();
   const char* filename = "import_incomplete_group.hkl";
   DiffractionDataSingleCrystal sc(c, false);
   {
      std::ofstream f(filename);
      f << "0 0 1\n0 0 2 11\n0 0 3\n0 0 4 12 2\n0 0 5\n0 0 6\n";
   }
   sc.ImportHklIobsGroup(filename);
   Check(sc.GetNbRefl() == 4, "Reflections of an incomplete group should be ignored");
   Check(CountGroups(SaveXML(sc)) == 2, "Wrong number of imported groups");
   Check(sc.GetChi2() >= 0, "Imported groups: invalid Chi2");

   // No group at all
   { std::ofstream f(filename); f << "0 0 1\n0 0 2\n"; }
   bool thrown = false;
   try { sc.ImportHklIobsGroup(filename); }
   catch(const ObjCrystException&) { thrown = true; }
   std::remove(filename);
   Check(thrown, "Importing a file without any complete group should throw");
   Check(sc.GetNbRefl() == 0, "There should not be any reflection after a failed import");
}

// Return true if loading the file throws an exception. All loaded objects are deleted.
bool LoadAllThrows(const std::string& xml)
{
   using namespace ObjCryst;
   const long nbData = gDiffractionDataSingleCrystalRegistry.GetNb();
   const long nbCrystal = gCrystalRegistry.GetNb();
   bool thrown = false;
   std::istringstream is(xml);
   try { XMLCrystFileLoadAllObject(is); }
   catch(const ObjCrystException&) { thrown = true; }
   while(gDiffractionDataSingleCrystalRegistry.GetNb() > nbData)
      delete &gDiffractionDataSingleCrystalRegistry.GetObj(gDiffractionDataSingleCrystalRegistry.GetNb() - 1);
   while(gCrystalRegistry.GetNb() > nbCrystal)
      delete &gCrystalRegistry.GetObj(gCrystalRegistry.GetNb() - 1);
   return thrown;
}

// A file truncated anywhere inside an object must throw instead of looping forever
void TestXMLTruncatedFile()
{
   using namespace ObjCryst;
   Crystal c = MakePbso4Crystal();
   c.SetName("xml-truncated");
   DiffractionDataSingleCrystal sc(c);
   SetTestReflections(sc, 3);
   std::ostringstream os;
   os.imbue(std::locale::classic());
   XMLCrystFileSaveGlobal(os);
   const std::string xml = os.str();

   Check(!LoadAllThrows(xml), "Complete XML file should be loaded");
   Check(!LoadAllThrows(""), "Empty XML file should not throw");
   const std::string vName[] = {"Crystal", "DiffractionDataSingleCrystal"};
   for(const std::string& name : vName)
   {
      const std::string endTag = "</" + name + ">";
      const std::size_t begin = xml.find("<" + name + " ");
      const std::size_t end = xml.find(endTag, begin) + endTag.size();
      Check((begin != std::string::npos) && (end > begin + endTag.size()), "Object missing in XML file");
      Check(!LoadAllThrows(xml.substr(0, begin)), "XML file truncated before an object should not throw");
      Check(!LoadAllThrows(xml.substr(0, end)), "XML file truncated after an object should not throw");
      Check(LoadAllThrows(xml.substr(0, end - 1)), "XML file truncated in the end tag should throw");
      for(std::size_t n = begin + 1; n < end; n += 13)
         Check(LoadAllThrows(xml.substr(0, n)), "XML file truncated in an object should throw");
   }
}

// Truncated or invalid lists must stop with an exception instead of looping forever
void TestSingleCrystalXMLInvalidList()
{
   using namespace ObjCryst;
   Crystal c = MakePbso4Crystal();
   c.SetName("xml-invalid-list");
   DiffractionDataSingleCrystal sc(c, false);
   SetTestReflections(sc, 3);
   const std::string xml = SaveXML(sc);
   const size_t start = xml.find("<HKLIobsSigmaWeightList>") + 24;
   const size_t end = xml.find("</HKLIobsSigmaWeightList>");
   std::vector<std::string> vXml;
   for(size_t i = start; i <= end; ++i) vXml.push_back(xml.substr(0, i));
   vXml.push_back(xml.substr(0, start) + " 0 0 a 1 1 1 " + xml.substr(end));
   ObjCrystException::verbose = false; // do not save a file for each exception
   for(const std::string& s : vXml)
   {
      DiffractionDataSingleCrystal sc2(c, false);
      bool caught = false;
      try
      {
         LoadXML(sc2, s);
      }
      catch(const ObjCrystException&)
      {
         caught = true;
      }
      Check(caught, "Truncated or invalid XML list should throw an exception");
   }
   ObjCrystException::verbose = true;
}

void TestInputFloat()
{
   using namespace ObjCryst;
   std::istringstream is(" 1.5 \n2.5<3.5");
   CheckNearAbs(InputFloat(is), 1.5, 1e-6, "InputFloat: value ended by a space");
   CheckNearAbs(InputFloat(is, '<'), 2.5, 1e-6, "InputFloat: value ended by endchar");
   is.get();
   CheckNearAbs(InputFloat(is), 3.5, 1e-6, "InputFloat: value ended by the end of the file");
   // End of file, then failed stream
   InputFloat(is);
   InputFloat(is);
   Check(!is.good(), "InputFloat: stream should not be good after the end of the file");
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
   else if(testName == "singlecrystal-xml-empty-list") TestSingleCrystalXMLEmptyList();
   else if(testName == "singlecrystal-xml-list") TestSingleCrystalXMLList();
   else if(testName == "singlecrystal-xml-interleaved-groups") TestSingleCrystalXMLInterleavedGroups();
   else if(testName == "singlecrystal-xml-invalid-list") TestSingleCrystalXMLInvalidList();
   else if(testName == "singlecrystal-replace-groups") TestSingleCrystalReplaceGroups();
   else if(testName == "singlecrystal-import-incomplete-group") TestSingleCrystalImportIncompleteGroup();
   else if(testName == "xml-truncated-file") TestXMLTruncatedFile();
   else if(testName == "input-float") TestInputFloat();
   else
   {
      std::cerr << "Unknown test case: " << testName << std::endl;
      return 2;
   }

   return 0;
}
