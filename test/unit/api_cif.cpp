// Extended unit tests for the CIF import machinery (CIF, CIFData classes).
#include <array>
#include <fstream>
#include <iostream>
#include <sstream>
#include <string>

#include "ObjCryst/ObjCryst/CIF.h"
#include "ObjCryst/ObjCryst/Crystal.h"
#include "ObjCryst/ObjCryst/IO.h"
#include "cctbx/sgtbx/space_group.h"

#include "test_common.h"

using namespace objcryst_test;

namespace
{

const char* const kCifPath = "../../test/data/cif/PbSO4-COD-1528837.cif";
// Quartz, P3221 with the origin shifted by c/3, only given by _space_group_symop_operation_xyz
const char* const kQuartzCifPath = "../../test/data/cif/quartz-COD-9000775.cif";

void TestCifImport()
{
   using namespace ObjCryst;
   std::ifstream cifIn(kCifPath);
   Check(cifIn.good(), "Unable to open COD CIF test file");
   CIF cif(cifIn, true, false);
   Crystal c;
   Crystal* result = CreateCrystalFromCIF(cif, false, true, false, false, &c);
   Check(result == &c, "CreateCrystalFromCIF returned wrong pointer");
   Check(c.GetSpaceGroup().GetSpaceGroupNumber() == 62, "CIF spacegroup mismatch");
   Check(c.GetNbScatterer() >= 5, "CIF import created too few scatterers");
}

void TestCifDataFields()
{
   using namespace ObjCryst;
   std::ifstream cifIn(kCifPath);
   Check(cifIn.good(), "Unable to open COD CIF test file");
   // Parse without auto-interpretation so we can inspect the raw CIFData first.
   CIF cif(cifIn, false, false);
   Check(!cif.mvData.empty(), "CIF should contain at least one data block");

   CIFData& data = cif.mvData.begin()->second;
   Check(data.mvLatticePar.empty(), "Lattice parameters should not be extracted before ExtractUnitCell()");
   data.ExtractUnitCell(false);
   Check(data.mvLatticePar.size() == 6, "ExtractUnitCell should populate 6 lattice parameters");
   CheckNearAbs(data.mvLatticePar[0], 8.482, 0.05, "CIF lattice parameter a mismatch");
   CheckNearAbs(data.mvLatticePar[1], 5.398, 0.05, "CIF lattice parameter b mismatch");
   CheckNearAbs(data.mvLatticePar[2], 6.959, 0.05, "CIF lattice parameter c mismatch");

   data.ExtractSpacegroup(false);
   Check(data.mSpacegroupNumberIT == "62", "CIF spacegroup IT number mismatch");

   data.ExtractAtomicPositions(false);
   Check(!data.mvAtom.empty(), "CIF should expose parsed atom records");
   Check(!data.mvAtom[0].mLabel.empty(), "CIF atom record should have a non-empty label");
}

void TestCifCoordinateConversion()
{
   using namespace ObjCryst;
   std::ifstream cifIn(kCifPath);
   Check(cifIn.good(), "Unable to open COD CIF test file");
   CIF cif(cifIn, false, false);
   CIFData& data = cif.mvData.begin()->second;
   data.ExtractUnitCell(false);
   data.CalcMatrices(false);

   REAL x = 0.1, y = 0.2, z = 0.3;
   const REAL x0 = x, y0 = y, z0 = z;
   data.f2c(x, y, z);
   data.c2f(x, y, z);
   CheckNearAbs(x, x0, 1e-4, "CIF fractional/cartesian round-trip failed for x");
   CheckNearAbs(y, y0, 1e-4, "CIF fractional/cartesian round-trip failed for y");
   CheckNearAbs(z, z0, 1e-4, "CIF fractional/cartesian round-trip failed for z");
}

void CheckCifParseFailure(const std::string& contents, const char* const message)
{
   using namespace ObjCryst;
   std::istringstream cifIn(contents);
   try
   {
      CIF cif(cifIn, false, false);
   }
   catch(const ObjCrystException&)
   {
      return;
   }
   Check(false, message);
}

void TestCifTruncatedValues()
{
   CheckCifParseFailure("_a\n", "CIF parser accepted a tag with no value");
   CheckCifParseFailure("_a\n# no value", "CIF parser accepted a comment instead of a tag value");
   CheckCifParseFailure("data_x\n_publ_section_title\n;\nunterminated\n",
                        "CIF parser accepted an unterminated semicolon text field");
   CheckCifParseFailure("data_x\n_chemical_name_common 'unterminated",
                        "CIF parser accepted an unterminated quoted string");
}

void CheckQuartz(const ObjCryst::Crystal& c, const char* const where)
{
   using namespace ObjCryst;
   const std::string w(where);
   Check(c.GetSpaceGroup().GetSpaceGroupNumber() == 154, (w + ": quartz spacegroup number mismatch").c_str());
   Check(c.GetSpaceGroup().GetCCTbxSpg().order_z() == 6, (w + ": quartz spacegroup order mismatch").c_str());
   // The y,x,2/3-z operator must be present (non-standard origin)
   const cctbx::sgtbx::rt_mx op("y,x,-z+2/3");
   bool found = false;
   for(unsigned int i = 0; i < c.GetSpaceGroup().GetCCTbxSpg().order_z(); i++)
      if(c.GetSpaceGroup().GetCCTbxSpg()(i).mod_positive() == op.mod_positive()) found = true;
   Check(found, (w + ": quartz CIF symmetry operator y,x,2/3-z is missing").c_str());
   // Si3O6 per cell: Si at (x,0,0) must be on the 2-fold axis (3 Si), not in a general position (6 Si)
   CheckNearAbs(c.GetWeight() * c.GetSpaceGroup().GetCCTbxSpg().order_z(), 180.25, 0.1,
                w + ": quartz unit cell mass mismatch");
}

void TestCifSymopOrigin()
{
   using namespace ObjCryst;
   std::ifstream cifIn(kQuartzCifPath);
   Check(cifIn.good(), "Unable to open quartz COD CIF test file");
   CIF cif(cifIn, true, false);
   Crystal c;
   CreateCrystalFromCIF(cif, false, true, false, false, &c);
   CheckQuartz(c, "CIF import");

   // Space group name must be usable to re-create it (e.g. when loading from XML)
   Crystal c2(c.GetLatticePar(0), c.GetLatticePar(1), c.GetLatticePar(2),
              c.GetLatticePar(3), c.GetLatticePar(4), c.GetLatticePar(5),
              c.GetSpaceGroup().GetName());
   Check(c2.GetSpaceGroup().GetCCTbxSpg() == c.GetSpaceGroup().GetCCTbxSpg(),
         "Space group re-created from its name differs");

   // CIF export and re-import
   std::stringstream ss;
   c.CIFOutput(ss);
   CIF cif2(ss, true, false);
   Crystal c3;
   CreateCrystalFromCIF(cif2, false, true, false, false, &c3);
   CheckQuartz(c3, "CIF export/re-import");
}

void TestSpaceGroupNonStandardOrigin()
{
   using namespace ObjCryst;
   // P21/c (b-unique) with a shifted origin: not a tabulated setting
   Crystal c(5., 6., 7., 1.6, 1.8, 1.6, "-P 2ybc (x+1/4,y,z)");
   const SpaceGroup& spg = c.GetSpaceGroup();
   Check(spg.GetSpaceGroupNumber() == 14, "Non-standard origin P21/c: wrong spacegroup number");
   Check(spg.GetUniqueAxis() == 1, "Non-standard origin P21/c: unique axis should be b");
   Check(spg.GetName() != "", "Non-standard origin P21/c: empty spacegroup name");
   Crystal c2(5., 6., 7., 1.6, 1.8, 1.6, spg.GetName());
   Check(c2.GetSpaceGroup().GetCCTbxSpg() == spg.GetCCTbxSpg(),
         "Non-standard origin P21/c: re-created from name differs");
   // Lattice constraints follow the monoclinic b-unique setting
   CheckNearAbs(c.GetLatticePar(3), M_PI / 2, 1e-6, "Non-standard origin P21/c: alpha should be 90");
   CheckNearAbs(c.GetLatticePar(5), M_PI / 2, 1e-6, "Non-standard origin P21/c: gamma should be 90");
}

// CIF data block of a P1 structure, with some carbon atoms 1.5 A apart
std::string CifBlock(const std::string& name, const int a, const int nbAtom, const std::string& alpha = "90")
{
   std::ostringstream s;
   s << "data_" << name << "\n_chemical_name_common " << name
     << "\n_cell_length_a " << a << "\n_cell_length_b 10\n_cell_length_c 10"
     << "\n_cell_angle_alpha " << alpha << "\n_cell_angle_beta 90\n_cell_angle_gamma 90"
     << "\n_symmetry_space_group_name_H-M 'P 1'\n";
   if(nbAtom > 0)
      s << "loop_\n_atom_site_label\n_atom_site_type_symbol\n_atom_site_fract_x\n"
           "_atom_site_fract_y\n_atom_site_fract_z\n_atom_site_B_iso_or_equiv\n";
   for(int i = 0; i < nbAtom; ++i) s << "C" << i << " C 0.1 0.1 " << 0.1 + i * 0.15 << " " << i + 1 << "\n";
   return s.str();
}

ObjCryst::CIF ParseCif(const std::string& contents)
{
   std::istringstream in(contents);
   return ObjCryst::CIF(in, true, false);
}

auto ObserverCounts()
{
   using namespace ObjCryst;
   return std::array<long, 7>{gRefinableObjRegistry.GetNb(), gTopRefinableObjRegistry.GetNb(),
                              gPowderPatternRegistry.GetNb(), gDiffractionDataSingleCrystalRegistry.GetNb(),
                              gCrystalRegistry.GetNb(), gScattererRegistry.GetNb(),
                              gScatteringPowerRegistry.GetNb()};
}

const ObjCryst::Crystal& LoadedCrystal(const ObjCryst::LoadedObjects& loaded, const std::size_t i)
{
   return dynamic_cast<const ObjCryst::Crystal&>(*loaded.GetRefinableRoots().at(i));
}

void TestCifOwnedCrystals()
{
   using namespace ObjCryst;
   Crystal existing;
   const auto baseline = ObserverCounts();
   // An atomless block is only used if there is no other crystal before
   CIF cif = ParseCif(CifBlock("a", 5, 0) + CifBlock("b", 6, 1) + CifBlock("c", 7, 0) + CifBlock("d", 8, 3));
   {
      const LoadedObjects loaded = CreateOwnedCrystalsFromCIF(cif, false);
      Check(loaded.GetRefinableRoots().size() == 3, "Expected three crystals");
      const char* const names[] = {"a", "b", "d"};
      const int cell[] = {5, 6, 8}, nbAtom[] = {0, 1, 3};
      for(std::size_t i = 0; i < 3; ++i)
      {
         const Crystal& c = LoadedCrystal(loaded, i);
         Check(c.GetName() == names[i], "Crystals should keep the order of the data blocks");
         CheckNearAbs(c.GetLatticePar(0), cell[i], 1e-4, "Wrong lattice parameter for one of the crystals");
         Check(c.GetNbScatterer() == nbAtom[i], "Wrong number of atoms for one of the crystals");
         Check(gCrystalRegistry.Find(&c) < 0 && gTopRefinableObjRegistry.Find(&c) < 0,
               "Owned crystals should not be in the project registries");
      }
   }
   Check(ObserverCounts() == baseline, "Released CIF crystals left some objects");
   {
      const LoadedObjects loaded = CreateOwnedCrystalsFromCIF(cif, false, true, false, false,
                                                              {make_ref<Crystal>()});
      Check(loaded.GetRefinableRoots().size() == 2, "Atomless blocks should be ignored with an approved Crystal");
   }
   Check(ObserverCounts() == baseline, "The approved Crystal should not be retained");
   {
      // Average Biso per element, and connected atoms
      const LoadedObjects loaded = CreateOwnedCrystalsFromCIF(cif, false, true, true, true);
      Check(LoadedCrystal(loaded, 1).GetScatteringPowerRegistry().GetNb() == 1, "Expected one scattering power");
      CheckNearAbs(LoadedCrystal(loaded, 1).GetScatteringPowerRegistry().GetObj(0).GetBiso(), 1., 1e-4,
                   "Average Biso should not depend on the other crystals");
      const Crystal& c = LoadedCrystal(loaded, 2);
      CheckNearAbs(c.GetScatteringPowerRegistry().GetObj(0).GetBiso(), 2., 1e-4, "Wrong average Biso");
      Check(c.GetNbScatterer() == 1 && c.GetScatt(0).GetClassName() == "Molecule", "Atoms were not connected");
   }
   Check(ObserverCounts() == baseline, "Released CIF molecules left some objects");

   // Handles survive the result
   ObjCryst::ref<RefinableObj> kept;
   {
      const LoadedObjects loaded = CreateOwnedCrystalsFromCIF(cif, false);
      kept = loaded.GetRefinableRoots().back();
   }
   Check(kept->GetName() == "d" && dynamic_cast<Crystal&>(*kept).GetScatteringComponentList().GetNbComponent() == 3,
         "A retained crystal should remain usable");
   kept.reset();
   Check(ObserverCounts() == baseline, "The last handle should release the crystal");

   CIF empty = ParseCif("data_x\n_chemical_name_common none\n");
   Check(CreateOwnedCrystalsFromCIF(empty, false).GetRefinableRoots().empty(), "Expected no crystal");
}

void FailWhenLastCrystalIsComplete(const std::string& message)
{
   if(message.find("Finished importing 3 atoms") != std::string::npos) throw std::runtime_error("cancelled");
}

void TestCifOwnedCrystalsFailure()
{
   using namespace ObjCryst;
   ObjCrystException::verbose = false; // Do not write an autosave file
   const auto baseline = ObserverCounts();

   CIF badCell = ParseCif(CifBlock("a", 5, 2) + CifBlock("b", 6, 1, "200"));
   bool rejected = false;
   try { const LoadedObjects loaded = CreateOwnedCrystalsFromCIF(badCell, false); }
   catch(const ObjCrystException&) { rejected = true; }
   Check(rejected, "Invalid lattice parameters should be rejected");
   Check(ObserverCounts() == baseline, "Failed CIF import left some objects");

   CIF cif = ParseCif(CifBlock("a", 5, 2) + CifBlock("b", 6, 3));
   const auto inform = fpObjCrystInformUser;
   fpObjCrystInformUser = FailWhenLastCrystalIsComplete;
   rejected = false;
   try { const LoadedObjects loaded = CreateOwnedCrystalsFromCIF(cif, false); }
   catch(const std::runtime_error&) { rejected = true; }
   Check(rejected && ObserverCounts() == baseline, "Cancelled CIF import left some objects");

   // In-place import only borrows the Crystal, even if it fails
   const auto borrowed = make_ref<Crystal>();
   CIF single = ParseCif(CifBlock("b", 6, 3));
   rejected = false;
   try { CreateCrystalFromCIF(single, false, true, false, false, borrowed.get()); }
   catch(const std::runtime_error&) { rejected = true; }
   fpObjCrystInformUser = inform;
   Check(rejected && borrowed->ref_count() == 1, "In-place import should not own the Crystal");
   Check(gCrystalRegistry.Find(*borrowed) >= 0, "Failed in-place import should keep the Crystal");
}

void TestCifMultipleLegacyCrystals()
{
   using namespace ObjCryst;
   CIF cif = ParseCif(CifBlock("a", 5, 2) + CifBlock("b", 6, 1));
   const long nb0 = gCrystalRegistry.GetNb();
   Crystal* const last = CreateCrystalFromCIF(cif, false);
   Check(gCrystalRegistry.GetNb() == nb0 + 2, "Each structure should have its own Crystal");
   const ObjCryst::ref<Crystal> first(&gCrystalRegistry.GetObj(nb0)), second(last);
   Check(first->GetName() == "a" && first->GetNbScatterer() == 2, "First crystal is wrong");
   Check(second->GetName() == "b" && second->GetNbScatterer() == 1, "Second crystal is wrong");
}

// CIF data block with a powder pattern
std::string CifPowderBlock(const std::string& name, const int nbPoint, const int iobs)
{
   std::ostringstream s;
   s << "data_" << name << "\n_diffrn_radiation_wavelength 1.5\nloop_\n_pd_meas_2theta_scan\n_pd_meas_counts_total\n";
   for(int i = 0; i < nbPoint; ++i) s << 10 + i << " " << iobs << "\n";
   return s.str();
}

// CIF data block with single crystal data
std::string CifSingleBlock(const std::string& name, const int nbRefl)
{
   std::ostringstream s;
   s << "data_" << name << "\nloop_\n_refln_index_h\n_refln_index_k\n_refln_index_l\n"
        "_refln_F_squared_meas\n_refln_F_squared_sigma\n";
   for(int i = 1; i <= nbRefl; ++i) s << i << " 0 0 " << 10 * i << " 1\n";
   return s.str();
}

void TestCifOwnedPowderPatterns()
{
   using namespace ObjCryst;
   const auto baseline = ObserverCounts();
   CIF cif = ParseCif(CifPowderBlock("a", 20, 100) + CifPowderBlock("b", 5, 1) + CifPowderBlock("c", 30, 400));
   const auto check = [](const PowderPattern& p, const unsigned long nbPoint, const REAL iobs)
   {
      Check(p.GetNbPoint() == nbPoint, "Wrong number of points for one of the patterns");
      CheckNearAbs(p.GetPowderPatternObs()(0), iobs, 1e-3, "Wrong intensity for one of the patterns");
      CheckNearAbs(p.GetWavelength(), 1.5, 1e-4, "Wrong wavelength for one of the patterns");
   };
   {
      const LoadedObjects loaded = CreateOwnedPowderPatternsFromCIF(cif);
      const auto& roots = loaded.GetRefinableRoots();
      Check(roots.size() == 2, "Expected two powder patterns");
      check(dynamic_cast<const PowderPattern&>(*roots[0]), 20, 100);
      check(dynamic_cast<const PowderPattern&>(*roots[1]), 30, 400);
      Check(gPowderPatternRegistry.GetNb() == baseline[2] && gTopRefinableObjRegistry.GetNb() == baseline[1],
            "Owned patterns should not be in the project registries");
   }
   Check(ObserverCounts() == baseline, "Released CIF powder patterns left some objects");
   CreatePowderPatternFromCIF(cif);
   {
      const long nb0 = baseline[2];
      Check(gPowderPatternRegistry.GetNb() == nb0 + 2, "Expected two legacy powder patterns");
      const ObjCryst::ref<PowderPattern> first(&gPowderPatternRegistry.GetObj(nb0)),
                                         second(&gPowderPatternRegistry.GetObj(nb0 + 1));
      check(*first, 20, 100);
      check(*second, 30, 400);
   }
   Check(ObserverCounts() == baseline, "Released legacy powder patterns left some objects");
   CIF empty = ParseCif(CifBlock("a", 5, 1));
   Check(CreateOwnedPowderPatternsFromCIF(empty).GetRefinableRoots().empty(), "Expected no powder pattern");
}

void FailAfterSecondData(const std::string& message)
{
   if(message.find("with 7 reflections") != std::string::npos) throw std::runtime_error("cancelled");
}

void TestCifOwnedSingleCrystalData()
{
   using namespace ObjCryst;
   Crystal existing;
   existing.SetName("existing");
   const auto baseline = ObserverCounts();
   CIF cif = ParseCif(CifBlock("a", 5, 1) + CifBlock("b", 6, 1) + CifSingleBlock("c", 4) + CifSingleBlock("d", 7));
   LoadedObjects loaded;
   {
      const LoadedObjects crystals = CreateOwnedCrystalsFromCIF(cif, false);
      loaded = CreateOwnedSingleCrystalDataFromCIF(cif, crystals.GetRefinableRoots());
   }
   {
      // The result keeps the last crystal, but only lists the data
      const auto& roots = loaded.GetRefinableRoots();
      Check(roots.size() == 2, "Expected two sets of single crystal data");
      const auto& first = dynamic_cast<const DiffractionDataSingleCrystal&>(*roots[0]);
      const auto& second = dynamic_cast<const DiffractionDataSingleCrystal&>(*roots[1]);
      Check(first.GetNbRefl() == 4 && second.GetNbRefl() == 7, "Wrong number of reflections");
      Check(&first.GetCrystal() == &second.GetCrystal() && first.GetCrystal().GetName() == "b",
            "The data should use the last crystal");
      Check(first.GetName() == "b", "The data should be named after the crystal");
      Check(first.GetIcalc().numElements() == 4, "The data should be usable");
      Check(gDiffractionDataSingleCrystalRegistry.GetNb() == baseline[3] &&
            gTopRefinableObjRegistry.GetNb() == baseline[1],
            "Owned data should not be in the project registries");
   }
   loaded = LoadedObjects{};
   Check(ObserverCounts() == baseline, "Released single crystal data left some objects");

   loaded = CreateOwnedSingleCrystalDataFromCIF(cif);
   {
      const auto& roots = loaded.GetRefinableRoots();
      Check(roots.size() == 3, "Expected a new crystal and two sets of data");
      const auto& data = dynamic_cast<const DiffractionDataSingleCrystal&>(*roots[2]);
      Check(&data.GetCrystal() == dynamic_cast<const Crystal*>(roots[0].get()), "The data should use the new crystal");
      Check(existing.GetClientRegistry().GetNb() == 0, "A crystal which was not approved should not be used");
   }
   loaded = LoadedObjects{};

   const auto approved = make_ref<Crystal>();
   const auto before = ObserverCounts();
   const auto inform = fpObjCrystInformUser;
   fpObjCrystInformUser = FailAfterSecondData;
   for(const bool useApproved : {true, false})
   {
      std::vector<ObjCryst::ref<RefinableObj>> roots;
      if(useApproved) roots.push_back(approved);
      bool rejected = false;
      try { loaded = CreateOwnedSingleCrystalDataFromCIF(cif, roots); }
      catch(const std::runtime_error&) { rejected = true; }
      Check(rejected && ObserverCounts() == before, "Cancelled import left some objects");
   }
   fpObjCrystInformUser = inform;
   Check(approved->ref_count() == 1 && approved->GetClientRegistry().GetNb() == 0,
         "Cancelled import should release the approved crystal");
}

} // namespace

int main(int argc, char* argv[])
{
   if(argc != 2)
   {
      std::cerr << "Usage: api_cif <test-case>" << std::endl;
      return 2;
   }

   const std::string testName = argv[1];

   if(testName == "cif-import") TestCifImport();
   else if(testName == "cif-data-fields") TestCifDataFields();
   else if(testName == "cif-coordinate-conversion") TestCifCoordinateConversion();
   else if(testName == "cif-truncated-values") TestCifTruncatedValues();
   else if(testName == "cif-symop-origin") TestCifSymopOrigin();
   else if(testName == "cif-owned-crystals") TestCifOwnedCrystals();
   else if(testName == "cif-owned-crystals-failure") TestCifOwnedCrystalsFailure();
   else if(testName == "cif-owned-powder-patterns") TestCifOwnedPowderPatterns();
   else if(testName == "cif-owned-single-crystal-data") TestCifOwnedSingleCrystalData();
   else if(testName == "cif-multiple-legacy-crystals") TestCifMultipleLegacyCrystals();
   else if(testName == "spacegroup-nonstandard-origin") TestSpaceGroupNonStandardOrigin();
   else
   {
      std::cerr << "Unknown test case: " << testName << std::endl;
      return 2;
   }

   return 0;
}
