#include "test_common.h"

#include <array>
#include <type_traits>
#include "ObjCryst/ObjCryst/IO.h"
#include "ObjCryst/RefinableObj/GlobalOptimObj.h"

using namespace ObjCryst;
using objcryst_test::Check;

namespace
{
static_assert(std::is_move_constructible<LoadedObjects>::value);
static_assert(std::is_move_assignable<LoadedObjects>::value);
static_assert(!std::is_copy_constructible<LoadedObjects>::value);
static_assert(!std::is_copy_assignable<LoadedObjects>::value);

auto ObserverCounts()
{
   return std::array<long, 8>{
      gRefinableObjRegistry.GetNb(), gTopRefinableObjRegistry.GetNb(),
      gCrystalRegistry.GetNb(), gDiffractionDataSingleCrystalRegistry.GetNb(),
      gPowderPatternRegistry.GetNb(), gOptimizationObjRegistry.GetNb(),
      gPowderPatternComponentRegistry.GetNb(), gScatteringPowerRegistry.GetNb()
   };
}

void TestOwnedRoots()
{
   Crystal existing;
   existing.SetName("Shared");
   const auto baseline = ObserverCounts();
   std::istringstream xml(R"(
<ObjCryst Revision="2024001">
  <Crystal Name="Shared" SpaceGroup="P 1">
    <ScatteringPowerAtom Name="carbon" Symbol="C"></ScatteringPowerAtom>
  </Crystal>
  <PowderPattern Name="pattern">
    <PowderPatternCrystal Name="phase" Crystal="Shared"></PowderPatternCrystal>
    <PowderPatternComponent Name="phase" Scale="1"/>
  </PowderPattern>
  <GlobalOptimObj Name="first">
    <RefinedObject ObjectType="Crystal" ObjectName="Shared"/>
  </GlobalOptimObj>
  <DiffractionDataSingleCrystal Name="single" Crystal="Shared"></DiffractionDataSingleCrystal>
  <FutureObject Name="ignored"></FutureObject>
  <Crystal Name="second crystal"></Crystal>
  <GlobalOptimObj Name="second">
    <RefinedObject ObjectType="PowderPattern" ObjectName="pattern"/>
  </GlobalOptimObj>
</ObjCryst>
)");
   {
      auto loaded = XMLCrystFileLoadOwnedObjects(xml);
      LoadedObjects moved(std::move(loaded));
      LoadedObjects active;
      active = std::move(moved);
      const auto &roots = active.GetRefinableRoots();
      Check(roots.size() == 4, "Expected four ordered refinable roots");
      auto *crystal = dynamic_cast<Crystal *>(roots[0].get());
      auto *pattern = dynamic_cast<PowderPattern *>(roots[1].get());
      auto *single = dynamic_cast<DiffractionDataSingleCrystal *>(roots[2].get());
      auto *secondCrystal = dynamic_cast<Crystal *>(roots[3].get());
      Check(crystal && crystal != &existing && crystal->GetName() == "Shared",
            "Expected the document's first Crystal");
      Check(pattern && pattern->GetName() == "pattern", "Expected the powder pattern second");
      Check(single && single->GetName() == "single", "Expected the single data third");
      Check(secondCrystal && secondCrystal->GetName() == "second crystal",
            "Expected the second Crystal last");
      Check(crystal->GetScatteringPowerRegistry().GetNb() == 1, "Crystal child was not loaded");
      Check(pattern->GetNbPowderPatternComponent() == 1, "Pattern phase was not loaded");
      auto &phase = dynamic_cast<PowderPatternDiffraction &>(pattern->GetPowderPatternComponent(0));
      Check(&single->GetCrystal() == crystal && &phase.GetCrystal() == crystal,
            "Diffraction data should resolve the document's Crystal");
      Check(active.GetOptimizerRoots().size() == 2, "Expected both optimizer roots");
      auto &first = *active.GetOptimizerRoots()[0];
      auto &second = *active.GetOptimizerRoots()[1];
      Check(first.GetName() == "first" && second.GetName() == "second",
            "Optimizers should retain file order");
      Check(&first.GetRefinedObjList().GetObj(0) == crystal, "Optimizer resolved a global Crystal");
      Check(&second.GetRefinedObjList().GetObj(0) == pattern, "Optimizer did not resolve the pattern");
      Check(gCrystalRegistry.Find(crystal) >= 0, "Loaded Crystal missing from the observer registry");
   }
   Check(ObserverCounts() == baseline, "Owned load did not release all roots and their children");
   const auto &optimizerClock = gOptimizationObjRegistry.GetRegistryClock();
   Check(optimizerClock < gDiffractionDataSingleCrystalRegistry.GetRegistryClock() &&
         optimizerClock < gPowderPatternRegistry.GetRegistryClock() &&
         gPowderPatternRegistry.GetRegistryClock() < gCrystalRegistry.GetRegistryClock(),
         "Optimizers should deregister before dependent models and their Crystals");
}

void TestFailedLoads()
{
   Crystal existing;
   existing.SetName("Global only");
   const auto baseline = ObserverCounts();
   const string prefix =
      "<ObjCryst><Crystal Name=\"Earlier\"><ScatteringPowerAtom Name=\"carbon\" Symbol=\"C\">"
      "</ScatteringPowerAtom></Crystal>";
   const char *invalid[] = {
      "",
      "</ObjCryst",
      "</Wrong>",
      "<PowderPattern Name=\"unfinished",
      "<PowderPattern><XIobsSigmaWeightList> ",
      "<DiffractionDataSingleCrystal Crystal=\"Earlier\"><HKLIobsSigmaWeightList>1 2",
      "<DiffractionDataSingleCrystal Crystal=\"Global only\"></DiffractionDataSingleCrystal></ObjCryst>",
      "<PowderPattern><PowderPatternCrystal Crystal=\"Global only\"></PowderPatternCrystal></PowderPattern></ObjCryst>",
      "<GlobalOptimObj><RefinedObject ObjectType=\"Crystal\" ObjectName=\"Global only\"/></GlobalOptimObj></ObjCryst>",
      "<GlobalOptimObj><RefinedObject ObjectType=\"Crystal\" ObjectName=\"Earlier\"/>"
   };
   for(const auto *suffix : invalid)
   {
      std::istringstream xml(prefix + suffix);
      bool rejected = false;
      try { const auto loaded = XMLCrystFileLoadOwnedObjects(xml); }
      catch(const ObjCrystException &) { rejected = true; }
      Check(rejected, "Invalid XML should fail");
      Check(!detail::IsLoadingXML(), "A failed load should be finished");
      Check(ObserverCounts() == baseline, "Failed load leaked a root or a registered child");
      Check(existing.GetClientRegistry().GetNb() == 0, "Failed load attached a client to an unrelated Crystal");
   }
}

void TestDuplicateNames()
{
   const auto baseline = ObserverCounts();
   {
      std::istringstream is(
         "<ObjCryst><Crystal Name=\"same\"></Crystal><Crystal Name=\"same\"></Crystal>"
         "<DiffractionDataSingleCrystal Name=\"data\" Crystal=\"same\"></DiffractionDataSingleCrystal></ObjCryst>");
      const auto loaded = XMLCrystFileLoadOwnedObjects(is);
      const auto &roots = loaded.GetRefinableRoots();
      Check(roots.size() == 3, "Two crystals with the same name should both be loaded");
      Check(&dynamic_cast<DiffractionDataSingleCrystal&>(*roots[2]).GetCrystal() == roots[1].get(),
            "A duplicate name should resolve to the last object");
   }
   Check(ObserverCounts() == baseline, "Duplicate names leaked a registration");
}
}

int main(int argc, char **argv)
{
   Check(argc == 2, "Expected an XML load test name");
   const string test = argv[1];
   if(test == "owned-roots") TestOwnedRoots();
   else if(test == "failed-loads") TestFailedLoads();
   else if(test == "duplicate-names") TestDuplicateNames();
   else Check(false, "Unknown XML load test name");
}
