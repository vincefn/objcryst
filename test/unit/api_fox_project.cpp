#include "test_common.h"

#include <array>
#include <stdexcept>
#include "Fox/src/FoxProject.h"
#include "ObjCryst/RefinableObj/GlobalOptimObj.h"

using namespace ObjCryst;
using objcryst_test::Check;

namespace
{
const char *const projectXML = R"(<ObjCryst>
  <Crystal Name="crystal" SpaceGroup="P 1"></Crystal>
  <PowderPattern Name="pattern">
    <PowderPatternCrystal Name="phase" Crystal="crystal"></PowderPatternCrystal>
    <PowderPatternComponent Name="phase" Scale="1"/>
  </PowderPattern>
  <DiffractionDataSingleCrystal Name="single" Crystal="crystal"></DiffractionDataSingleCrystal>
  <GlobalOptimObj Name="optimizer">
    <RefinedObject ObjectType="Crystal" ObjectName="crystal"/>
    <RefinedObject ObjectType="PowderPattern" ObjectName="pattern"/>
  </GlobalOptimObj>
</ObjCryst>)";

// Numbers of objects in all the project registries, then of all live objects
std::array<long, 6> Counts()
{
   return {gCrystalRegistry.GetNb(), gPowderPatternRegistry.GetNb(),
           gDiffractionDataSingleCrystalRegistry.GetNb(), gOptimizationObjRegistry.GetNb(),
           gTopRefinableObjRegistry.GetNb(), gRefinableObjRegistry.GetNb()};
}

void Load(FoxProject &project, const string &xml)
{
   std::istringstream is(xml);
   project.LoadXML(is);
}

template<class F> void CheckThrows(F function, const char *message)
{
   bool thrown = false;
   try { function(); }
   catch(const std::exception &) { thrown = true; }
   catch(const ObjCrystException &) { thrown = true; }
   Check(thrown, message);
}

void TestLoadClear()
{
   Crystal unrelated;
   unrelated.SetName("unrelated");
   const auto baseline = Counts();
   FoxProject project;
   for(int i = 0; i < 2; ++i)
   {
      Load(project,projectXML);
      Check(project.GetRefinableRoots().size() == 3 && project.GetNbOptimizerRoots() == 1,
            "The project should own all the objects of the file");
      const auto counts = Counts();
      for(int j = 0; j < 4; ++j) Check(counts[j] == baseline[j]+1, "Each object should be listed once");
      Check(counts[4] == baseline[4]+3, "Optimizers are not refinable objects");
      Check(&gOptimizationObjRegistry.GetObj("optimizer").GetRefinedObjList().GetObj(0)
            == project.GetRefinableRoots()[0].get(), "The optimizer should use the Crystal of the project");

      // Data can be added to a loaded project
      Load(project,"<ObjCryst><DiffractionDataSingleCrystal Name=\"added\" Crystal=\"crystal\">"
                   "</DiffractionDataSingleCrystal></ObjCryst>");
      Check(&gDiffractionDataSingleCrystalRegistry.GetObj("added").GetCrystal()
            == project.GetRefinableRoots()[0].get(), "Added data should use the Crystal of the project");
      project.Clear();
      Check(Counts() == baseline, "Clear should release the project, and nothing else");
      project.Clear();
      Check(Counts() == baseline, "A second Clear should do nothing");
   }
   {
      FoxProject temporary;
      Load(temporary,projectXML);
   }
   Check(Counts() == baseline, "The destructor should release the project");
   Check(gCrystalRegistry.Find(&unrelated) >= 0, "An unrelated Crystal should remain listed");
}

void TestFailedLoad()
{
   FoxProject project;
   Load(project,projectXML);
   const auto before = Counts();
   const auto roots = project.GetRefinableRoots();
   const auto unchanged = [&]
   {
      return Counts() == before && project.GetRefinableRoots() == roots && project.GetNbOptimizerRoots() == 1;
   };
   CheckThrows([&]{ Load(project,string(projectXML).substr(0,400)); }, "A truncated file should be rejected");
   Check(unchanged(), "A truncated file changed the project");
   CheckThrows([&]{ project.LoadXML(string("no such file.xml")); }, "A missing file should be rejected");
   CheckThrows([&]{ std::istringstream is("data_empty\n_cell_length_a 1\n"); project.LoadCIF(is,false); },
               "A CIF without any data should be rejected");
   Check(unchanged(), "A failed import changed the project");

   auto external = make_ref<Crystal>();
   external->SetName("external");
   const auto withExternal = Counts();
   CheckThrows([&]
   {
      std::istringstream is("<ObjCryst><Crystal Name=\"new\"></Crystal><DiffractionDataSingleCrystal "
                            "Crystal=\"external\"></DiffractionDataSingleCrystal></ObjCryst>");
      project.Adopt(XMLCrystFileLoadOwnedObjects(is,{external}));
   }, "Data which use a Crystal outside the project should be rejected");
   CheckThrows([&]{ project.Adopt(ObjCryst::ref<RefinableObj>()); }, "An empty handle should be rejected");
   {
      const auto background = make_ref<PowderPatternBackground>();
      CheckThrows([&]{ project.Adopt(background); }, "Only project objects can be adopted");
   }
   Check(Counts() == withExternal, "A rejected object is still listed");
   external.reset();
   Check(unchanged(), "A rejected object changed the project");
}

void TestExternalOwners()
{
   const auto baseline = Counts();
   ObjCryst::ref<RefinableObj> crystal, single;
   {
      FoxProject project;
      Load(project,projectXML);
      crystal = project.GetRefinableRoots()[0];
      single = project.GetRefinableRoots()[2];
      project.Clear();
      const auto counts = Counts();
      for(int i = 0; i < 5; ++i) Check(counts[i] == baseline[i], "A removed object should not be listed");
   }
   Check(crystal->ref_count() == 2 && single->ref_count() == 1, "Only the external owners and the data should remain");
   auto &data = dynamic_cast<DiffractionDataSingleCrystal&>(*single);
   Check(&data.GetCrystal() == crystal.get(), "Removed data should keep their Crystal");
   crystal.reset();
   data.GenHKLFullSpace2(1,true);
   Check(data.GetFhklCalcSq().numElements() == data.GetNbRefl(), "Removed data should remain usable");
   crystal = &data.GetCrystal();
   {
      FoxProject project;
      project.Adopt(crystal);
      Check(gCrystalRegistry.GetNb() == baseline[0]+1, "A removed Crystal can be adopted again");
   }
   Check(crystal->ref_count() == 2 && gCrystalRegistry.GetNb() == baseline[0], "Adoption should end with the project");
   single.reset();
   crystal.reset();
   Check(Counts() == baseline, "The last owner should release the objects");
}

void TestDuplicateAdoption()
{
   const auto baseline = Counts();
   const auto crystal = make_ref<Crystal>();
   FoxProject project;
   Check(project.GetRefinableRoots().empty(), "A new Crystal should not enter the project by itself");
   project.Adopt(crystal);
   project.Adopt(crystal);
   Check(project.GetRefinableRoots().size() == 1 && crystal->ref_count() == 2, "A Crystal should be owned once");
   Check(gCrystalRegistry.GetNb() == baseline[0]+1 && gTopRefinableObjRegistry.GetNb() == baseline[4]+1,
         "A Crystal should be listed once");
   project.Clear();
   Check(crystal->ref_count() == 1 && gCrystalRegistry.GetNb() == baseline[0], "Clear should remove the Crystal");
}

void TestReplace()
{
   const auto baseline = Counts();
   {
      FoxProject project;
      Load(project,projectXML);
      const auto before = Counts();
      const auto *old = project.GetRefinableRoots()[0].get();
      CheckThrows([&]
      {
         std::istringstream is("<ObjCryst><DiffractionDataSingleCrystal Crystal=\"crystal\">"
                               "</DiffractionDataSingleCrystal></ObjCryst>");
         project.Replace(XMLCrystFileLoadOwnedObjects(is,project.GetRefinableRoots()));
      }, "New objects which use the replaced ones should be rejected");
      Check(Counts() == before && project.GetRefinableRoots()[0].get() == old, "A failed Replace changed the project");

      std::istringstream is(projectXML);
      project.Replace(XMLCrystFileLoadOwnedObjects(is));
      Check(Counts() == before && project.GetRefinableRoots().size() == 3 && project.GetNbOptimizerRoots() == 1,
            "Replace should leave only the new objects");
      Check(&gCrystalRegistry.GetObj("crystal") == project.GetRefinableRoots()[0].get(),
            "Replace should list the new Crystal");
   }
   Check(Counts() == baseline, "Replace leaked an object");
}

void TestAdoptOptimizer()
{
   const auto baseline = Counts();
   {
      FoxProject project;
      CheckThrows([&] {project.Adopt(std::unique_ptr<OptimizationObj>());}, "An empty optimizer should be rejected");
      const auto crystal = make_ref<Crystal>();
      project.Adopt(crystal);
      std::unique_ptr<OptimizationObj> optimizer(new MonteCarloObj("new"));
      optimizer->AddRefinableObj(*crystal);
      project.Adopt(std::move(optimizer));
      Check(!optimizer && project.GetNbOptimizerRoots() == 1, "The project should own the optimizer");
      Check(gOptimizationObjRegistry.GetNb() == baseline[3]+1, "The optimizer should be listed once");
      project.Clear();
      Check(gOptimizationObjRegistry.GetNb() == baseline[3], "Clear should remove the optimizer");
   }
   Check(Counts() == baseline, "An adopted optimizer leaked an object");
}

const char *const singleCrystalCIF =
   "\ndata_reflections\nloop_\n_refln_index_h\n_refln_index_k\n_refln_index_l\n"
   "_refln_F_squared_meas\n_refln_F_squared_sigma\n1 0 0 10. 1.\n0 1 0 20. 1.\n0 0 1 30. 1.\n";

void TestCIF(const string &rootDir)
{
   const auto baseline = Counts();
   {
      std::ifstream in(rootDir+"/test/data/cif/PbSO4-COD-1528837.cif");
      std::stringstream cif;
      cif << in.rdbuf() << singleCrystalCIF;
      FoxProject project;
      project.LoadCIF(cif,false,false);
      const auto &roots = project.GetRefinableRoots();
      Check(roots.size() == 2 && roots[0]->GetClassName() == "Crystal", "Expected one Crystal and its data");
      Check(dynamic_cast<Crystal&>(*roots[0]).GetNbScatterer() > 0, "The Crystal should have atoms");
      Check(&dynamic_cast<DiffractionDataSingleCrystal&>(*roots[1]).GetCrystal() == roots[0].get(),
            "The data should use the Crystal of the same CIF");
      Check(gCrystalRegistry.GetNb() == baseline[0]+1 && gDiffractionDataSingleCrystalRegistry.GetNb() == baseline[2]+1,
            "The new objects should be listed");
   }
   Check(Counts() == baseline, "The CIF import leaked an object");
}

void TestCIFDiffractionOnly()
{
   const auto baseline = Counts();
   {
      FoxProject project;
      std::istringstream first(singleCrystalCIF), second(singleCrystalCIF);
      project.LoadCIF(first,false);
      Check(project.GetRefinableRoots().size() == 2, "Data without a structure need a new Crystal");
      project.LoadCIF(second,false);
      const auto &roots = project.GetRefinableRoots();
      Check(roots.size() == 3 && &dynamic_cast<DiffractionDataSingleCrystal&>(*roots[2]).GetCrystal() == roots[0].get(),
            "Data without a structure should use the Crystal of the project");
   }
   Check(Counts() == baseline, "The CIF import leaked an object");
}
}

int main(int argc, char **argv)
try
{
   Check(argc == 3, "Expected a test name and the root directory");
   ObjCrystException::verbose = false;
   const string test = argv[1];
   if(test == "load-clear") TestLoadClear();
   else if(test == "failed-load") TestFailedLoad();
   else if(test == "external-owners") TestExternalOwners();
   else if(test == "duplicate-adoption") TestDuplicateAdoption();
   else if(test == "replace") TestReplace();
   else if(test == "adopt-optimizer") TestAdoptOptimizer();
   else if(test == "cif") TestCIF(argv[2]);
   else if(test == "cif-diffraction-only") TestCIFDiffractionOnly();
   else Check(false, "Unknown Fox project test name");
   return 0;
}
catch(const ObjCrystException &error) { Check(false, error.message.c_str()); }
