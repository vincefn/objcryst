// Extended unit tests for the CIF import machinery (CIF, CIFData classes).
#include <fstream>
#include <iostream>
#include <sstream>
#include <string>

#include "ObjCryst/ObjCryst/CIF.h"
#include "ObjCryst/ObjCryst/Crystal.h"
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
   else if(testName == "spacegroup-nonstandard-origin") TestSpaceGroupNonStandardOrigin();
   else
   {
      std::cerr << "Unknown test case: " << testName << std::endl;
      return 2;
   }

   return 0;
}
