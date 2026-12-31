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

auto ProjectRegistryClocks()
{
   return std::array<RefinableObjClock, 5>{
      gTopRefinableObjRegistry.GetRegistryClock(), gCrystalRegistry.GetRegistryClock(),
      gDiffractionDataSingleCrystalRegistry.GetRegistryClock(),
      gPowderPatternRegistry.GetRegistryClock(), gOptimizationObjRegistry.GetRegistryClock()
   };
}

void CheckProjectRegistriesUnchanged(const std::array<RefinableObjClock, 5> &before)
{
   const auto after = ProjectRegistryClocks();
   for(std::size_t i = 0; i < before.size(); ++i)
      Check(!(before[i] < after[i]) && !(after[i] < before[i]), "Owned load changed a project registry");
}

void TestOwnedRoots()
{
   Crystal existing;
   existing.SetName("Shared");
   auto approved = make_ref<Crystal>();
   auto other = make_ref<Crystal>();
   approved->SetName("Shared");
   other->SetName("Shared");
   const auto baseline = ObserverCounts();
   const auto projectClocks = ProjectRegistryClocks();
   std::istringstream xml(R"(
<ObjCryst Revision="2024001">
  <Crystal Name="Shared" SpaceGroup="P 1">
    <ScatteringPowerAtom Name="carbon" Symbol="C"></ScatteringPowerAtom>
  </Crystal>
  <PowderPattern Name="pattern">
    <PowderPatternCrystal Name="phase" Crystal="Shared">
      <DiffractionDataSingleCrystal Name="nested" Crystal="Shared"></DiffractionDataSingleCrystal>
    </PowderPatternCrystal>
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
      auto loaded = XMLCrystFileLoadOwnedObjects(xml,{approved,other});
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
      const auto &clients = crystal->GetClientRegistry();
      const long nestedIndex = clients.Find(string("nested"));
      Check(nestedIndex >= 0, "Le Bail data did not resolve the document's Crystal");
      const auto &nested = dynamic_cast<const DiffractionDataSingleCrystal &>(clients.GetObj(nestedIndex));
      Check(&nested.GetCrystal() == crystal, "Le Bail data resolved a global Crystal");
      Check(existing.GetClientRegistry().GetNb() == 0, "External Crystal should have no staged clients");
      Check(approved->GetClientRegistry().GetNb() == 0 && other->GetClientRegistry().GetNb() == 0,
            "The document Crystal should take precedence over ambiguous approved roots");
      Check(gCrystalRegistry.Find(&existing) >= 0, "Owned load removed the existing Crystal");
      CheckProjectRegistriesUnchanged(projectClocks);
   }
   Check(ObserverCounts() == baseline, "Owned load did not release all roots and their children");
   CheckProjectRegistriesUnchanged(projectClocks);
}

void TestApprovedRoots(const string &filename, bool usePath)
{
   Crystal observer;
   observer.SetName("Shared");
   const auto baseline = ObserverCounts();
   bool destroyed = false;
   struct TrackedCrystal : Crystal
   {
      explicit TrackedCrystal(bool &destroyed) : mDestroyed(destroyed) {}
      ~TrackedCrystal() override
      {
         Check(GetClientRegistry().GetNb() == 0, "Approved Crystal died before its staged clients");
         mDestroyed = true;
      }
      bool &mDestroyed;
   };
   LoadedObjects result;
   Crystal *selected = nullptr;
   PowderPattern *externalPattern = nullptr;
   const auto projectClocks = [&]
   {
      auto crystal = make_ref<TrackedCrystal>(destroyed);
      crystal->SetName("Shared");
      selected = crystal.get();
      auto pattern = make_ref<PowderPattern>();
      pattern->SetName("Shared");
      externalPattern = pattern.get();
      const auto clocks = ProjectRegistryClocks();
      const std::vector<ObjCryst::ref<RefinableObj>> approvals{crystal,pattern,crystal,{}};
      if(usePath) result = XMLCrystFileLoadOwnedObjects(filename,approvals);
      else
      {
         std::ifstream xml(filename);
         Check(xml.good(), "Cannot open the approved roots XML fixture");
         result = XMLCrystFileLoadOwnedObjects(xml,approvals);
      }
      return clocks;
   }();

   Check(!destroyed, "Loaded result should keep approved roots alive");
   const auto &roots = result.GetRefinableRoots();
   Check(roots.size() == 2, "Approved roots should not be listed as loaded roots");
   auto &single = dynamic_cast<DiffractionDataSingleCrystal &>(*roots[0]);
   auto &pattern = dynamic_cast<PowderPattern &>(*roots[1]);
   auto &phase = dynamic_cast<PowderPatternDiffraction &>(pattern.GetPowderPatternComponent(0));
   Check(&single.GetCrystal() == selected && &phase.GetCrystal() == selected,
         "Single and powder data should resolve the approved Crystal");
   const auto &clients = selected->GetClientRegistry();
   const auto &nested = dynamic_cast<const DiffractionDataSingleCrystal &>(clients.GetObj("nested"));
   Check(&nested.GetCrystal() == selected, "Nested Le Bail data should resolve the approved Crystal");
   const auto &refined = result.GetOptimizerRoots()[0]->GetRefinedObjList();
   Check(refined.GetNb() == 2 && &refined.GetObj(0) == selected && &refined.GetObj(1) == externalPattern,
         "Optimizer should resolve approved roots by both name and class");
   Check(observer.GetClientRegistry().GetNb() == 0, "Owned load used the unrelated Crystal observer");
   CheckProjectRegistriesUnchanged(projectClocks);
   result = LoadedObjects{};
   Check(destroyed, "Loaded result should release its pins when cleared");
   Check(ObserverCounts() == baseline, "Clearing the result leaked loaded or approved roots");
}

void TestFailedExternalReferences()
{
   auto crystal = make_ref<Crystal>();
   auto other = make_ref<Crystal>();
   auto wrongClass = make_ref<PowderPattern>();
   crystal->SetName("Shared");
   other->SetName("Shared");
   wrongClass->SetName("Shared");
   const auto baseline = ObserverCounts();
   const auto clocks = ProjectRegistryClocks();
   const string prefix =
      "<ObjCryst><DiffractionDataSingleCrystal Crystal=\"Shared\"></DiffractionDataSingleCrystal>";
   const auto reject = [&](const string &input, const std::vector<ObjCryst::ref<RefinableObj>> &approvals,
                           const string &expected)
   {
      std::istringstream xml(input);
      bool rejected = false;
      const auto before = crystal->ref_count();
      try { const auto loaded = XMLCrystFileLoadOwnedObjects(xml,approvals); }
      catch(const ObjCrystException &error) { rejected = error.message.find(expected) != string::npos; }
      Check(rejected, "Owned load should report the failed reference or incomplete input");
      Check(crystal->ref_count() == before, "Failed load did not release its approved pins");
      Check(crystal->GetClientRegistry().GetNb() == 0 && other->GetClientRegistry().GetNb() == 0,
            "Failed load left a client on an approved Crystal");
      Check(ObserverCounts() == baseline, "Failed load leaked a root or a registered child");
      CheckProjectRegistriesUnchanged(clocks);
   };
   {
      std::istringstream xml(prefix+"</ObjCryst>");
      const auto loaded = XMLCrystFileLoadOwnedObjects(xml,{other,crystal});
      Check(&dynamic_cast<DiffractionDataSingleCrystal&>(*loaded.GetRefinableRoots()[0]).GetCrystal() == crystal.get(),
            "The last approved object with this name should be used");
   }
   reject(prefix+"</ObjCryst>",{wrongClass},"This XML file needs a Crystal named \"Shared\"");
   const string optimizer = "<GlobalOptimObj><RefinedObject ObjectType=\"Crystal\" ObjectName=\"Shared\"/>";
   reject(prefix+optimizer+"<RefinedObject ObjectType=\"Crystal\" ObjectName=\"missing\"/>"
          "</GlobalOptimObj></ObjCryst>",{crystal},"This XML file needs a Crystal named \"missing\"");
   reject(prefix+optimizer+"</GlobalOptimObj>",{crystal},"Incomplete or invalid ObjCryst XML input");
}

void TestFailedLoads()
{
   Crystal existing;
   existing.SetName("Global only");
   const auto baseline = ObserverCounts();
   const auto projectClocks = ProjectRegistryClocks();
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
      CheckProjectRegistriesUnchanged(projectClocks);
      Check(existing.GetClientRegistry().GetNb() == 0, "Failed load attached a client to an unrelated Crystal");
   }
}

void TestDuplicateNames()
{
   const auto baseline = ObserverCounts();
   const string xml =
      "<ObjCryst><Crystal Name=\"same\"></Crystal><Crystal Name=\"same\"></Crystal>"
      "<DiffractionDataSingleCrystal Name=\"data\" Crystal=\"same\"></DiffractionDataSingleCrystal></ObjCryst>";
   {
      std::istringstream is(xml);
      const auto loaded = XMLCrystFileLoadOwnedObjects(is);
      const auto &roots = loaded.GetRefinableRoots();
      Check(roots.size() == 3, "Two crystals with the same name should both be loaded");
      Check(&dynamic_cast<DiffractionDataSingleCrystal&>(*roots[2]).GetCrystal() == roots[1].get(),
            "A duplicate name should resolve to the last object, as with the legacy loader");
   }
   {
      std::istringstream is(xml);
      XMLCrystFileLoadAllObject(is);
      std::unique_ptr<DiffractionDataSingleCrystal> single(&gDiffractionDataSingleCrystalRegistry.GetObj("data"));
      std::unique_ptr<Crystal> last(&gCrystalRegistry.GetObj("same"));
      Check(&single->GetCrystal() == last.get(), "The legacy loader should use the last duplicate");
      single.reset();
      last.reset();
      std::unique_ptr<Crystal> first(&gCrystalRegistry.GetObj("same"));
   }
   Check(ObserverCounts() == baseline, "Duplicate names leaked a registration");
}

void TestLegacyRegistration()
{
   const auto baseline = ObserverCounts();
   {
      Crystal crystal;
      PowderPattern pattern;
      DiffractionDataSingleCrystal single(crystal);
      MonteCarloObj optimizer("optimizer");
      Check(optimizer.GetName() == "optimizer", "A literal name should be used");
      Check(gCrystalRegistry.Find(&crystal) >= 0 &&
            gPowderPatternRegistry.Find(&pattern) >= 0 &&
            gDiffractionDataSingleCrystalRegistry.Find(&single) >= 0 &&
            gOptimizationObjRegistry.Find(&optimizer) >= 0,
            "Ordinary constructors should register roots");
      Check(gTopRefinableObjRegistry.GetNb() == baseline[1] + 3,
            "Ordinary model constructors should register top-level models");
   }
   Check(ObserverCounts() == baseline, "Ordinary roots should deregister on destruction");

   {
      const auto clocks = ProjectRegistryClocks();
      {
         Crystal crystal(false), triclinic(5, 6, 7, 1.5, 1.6, 1.7, "P -1", false);
         PowderPattern pattern(false);
         DiffractionDataSingleCrystal single(crystal, false);
         MonteCarloObj optimizer("optimizer", false);
      }
      CheckProjectRegistriesUnchanged(clocks);
   }

   {
      class UnserializableCrystal : public Crystal
      {
         void XMLOutput(std::ostream &, int) const override
         {
            throw std::runtime_error("Cannot serialize crystal");
         }
      };
      UnserializableCrystal source;
      const auto counts = ObserverCounts();
      bool rejected = false;
      try { const Crystal copy(source); }
      catch(const std::runtime_error &) { rejected = true; }
      Check(rejected, "Crystal copy should report a serialization error");
      Check(ObserverCounts() == counts, "Failed Crystal copy leaked a registration");
   }

   {
      std::istringstream xml(R"(
<ObjCryst>
  <Crystal Name="legacy crystal"></Crystal>
  <PowderPattern Name="legacy pattern"></PowderPattern>
  <DiffractionDataSingleCrystal Name="legacy data" Crystal="legacy crystal"></DiffractionDataSingleCrystal>
  <GlobalOptimObj Name="legacy optimizer">
    <RefinedObject ObjectType="Crystal" ObjectName="legacy crystal"/>
  </GlobalOptimObj>
</ObjCryst>
)");
      XMLCrystFileLoadAllObject(xml);
      std::unique_ptr<Crystal> crystal(&gCrystalRegistry.GetObj("legacy crystal"));
      std::unique_ptr<PowderPattern> pattern(&gPowderPatternRegistry.GetObj("legacy pattern"));
      std::unique_ptr<DiffractionDataSingleCrystal> single(&gDiffractionDataSingleCrystalRegistry.GetObj("legacy data"));
      std::unique_ptr<OptimizationObj> optimizer(&gOptimizationObjRegistry.GetObj("legacy optimizer"));
      Check(gTopRefinableObjRegistry.GetNb() == baseline[1] + 3,
            "Legacy XML should publish its top-level models");
      Check(&single->GetCrystal() == crystal.get() && &optimizer->GetRefinedObjList().GetObj(0) == crystal.get(),
            "Legacy XML should resolve its globally registered models");
   }
   Check(ObserverCounts() == baseline, "Released legacy XML roots should deregister");
}
}

int main(int argc, char **argv)
{
   Check(argc >= 2, "Expected an XML load test name");
   const string test = argv[1];
   if(test == "owned-roots") TestOwnedRoots();
   else if(test == "approved-roots-stream" || test == "approved-roots-path")
   {
      Check(argc == 3, "Expected an XML fixture path");
      TestApprovedRoots(argv[2],test == "approved-roots-path");
   }
   else if(test == "failed-external-references") TestFailedExternalReferences();
   else if(test == "failed-loads") TestFailedLoads();
   else if(test == "legacy-registration") TestLegacyRegistration();
   else if(test == "duplicate-names") TestDuplicateNames();
   else Check(false, "Unknown XML load test name");
}
