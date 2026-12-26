// Extended unit tests for the Crystal, UnitCell, Scatterer and Atom classes.
#include <cmath>
#include <iostream>
#include <string>

#include "ObjCryst/ObjCryst/Atom.h"
#include "ObjCryst/ObjCryst/Crystal.h"
#include "ObjCryst/ObjCryst/Molecule.h"
#include "ObjCryst/ObjCryst/ZScatterer.h"
#include "ObjCryst/ObjCryst/ScatteringPower.h"
#include "ObjCryst/ObjCryst/UnitCell.h"
#include "ObjCryst/RefinableObj/IO.h"

#include "test_common.h"

using namespace objcryst_test;

namespace
{

void TestScatteringPowerAtom()
{
   using namespace ObjCryst;
   ScatteringPowerAtom o("O", "O", 1.2);
   Check(o.GetAtomicNumber() == 8, "Atomic number mismatch for oxygen");
   Check(o.GetAtomicWeight() > 10.0, "Atomic weight for oxygen invalid");
   Check(o.GetRadius() > 0.1, "Atomic radius should be positive");
   Check(o.GetCovalentRadius() > 0.1, "Covalent radius should be positive");
   Check(o.GetForwardScatteringFactor(RAD_XRAY) > 0, "Forward scattering factor should be positive");
   Check(o.GetForwardScatteringFactor(RAD_NEUTRON) != 0, "Neutron scattering length should be non-zero");
   Check(o.GetSymbol() == "O", "ScatteringPowerAtom symbol mismatch");
}

void TestCrystalAndAtom()
{
   using namespace ObjCryst;
   const auto cOwner = MakePbso4Crystal();
   Crystal& c = *cOwner;
   Check(c.GetNbScatterer() == 5, "Crystal should contain 5 scatterers");
   Check(c.GetScatteringPowerRegistry().GetNb() == 3, "Crystal should contain 3 scattering powers");

   Atom& pb = dynamic_cast<Atom&>(c.GetScatt(0));
   pb.SetX(0.2);
   pb.SetY(0.3);
   pb.SetZ(0.4);
   Check(std::fabs(pb.GetX() - 0.2) < 1e-6, "Atom X coordinate update failed");
   Check(pb.GetMass() > 1., "Atom mass should be positive");
   Check(!pb.IsDummy(), "Pb atom should not be dummy");

   // Restore original position so the crystal remains a valid PbSO4 structure.
   pb.SetX(.1882);
   pb.SetY(.250);
   pb.SetZ(.167);

   Check(&c.GetScatt("Pb1") == &c.GetScatt(0), "Crystal::GetScatt(name) should match GetScatt(index)");
}

void TestCrystalScattererManagement()
{
   using namespace ObjCryst;
   const auto cOwner = MakePbso4Crystal();
   Crystal& c = *cOwner;
   const long nbBefore = c.GetNbScatterer();
   Scatterer& toRemove = const_cast<Scatterer&>(c.GetScatt("O3"));
   c.RemoveScatterer(&toRemove);
   Check(c.GetNbScatterer() == nbBefore - 1, "Crystal::RemoveScatterer should decrement scatterer count");

   const CrystMatrix_REAL distTable = c.GetMinDistanceTable(0.1);
   Check(distTable.rows() == c.GetNbScatterer(), "Min-distance table rows should match scatterer count");
   Check(distTable.cols() == c.GetNbScatterer(), "Min-distance table cols should match scatterer count");
}

void TestUnitCellGeometry()
{
   using namespace ObjCryst;
   UnitCell cell(8.516, 5.399, 6.989, "Pnma");
   Check(cell.GetSpaceGroup().GetSpaceGroupNumber() == 62, "UnitCell spacegroup mismatch for Pnma");

   CheckNearAbs(cell.GetLatticePar(0), 8.516, 1e-4, "UnitCell lattice parameter a mismatch");
   CheckNearAbs(cell.GetLatticePar(1), 5.399, 1e-4, "UnitCell lattice parameter b mismatch");
   CheckNearAbs(cell.GetLatticePar(2), 6.989, 1e-4, "UnitCell lattice parameter c mismatch");
   CheckNearAbs(cell.GetLatticePar(3), M_PI / 2, 1e-4, "UnitCell alpha angle should be 90 degrees for Pnma");

   const REAL expectedVolume = 8.516 * 5.399 * 6.989;
   CheckNearAbsRel(cell.GetVolume(), expectedVolume, 1e-2, 1e-4, "UnitCell volume mismatch for orthorhombic cell");

   const CrystMatrix_REAL& bMatrix = cell.GetBMatrix();
   Check(bMatrix.rows() == 3 && bMatrix.cols() == 3, "B matrix should be 3x3");
   const CrystMatrix_REAL& orthMatrix = cell.GetOrthMatrix();
   Check(orthMatrix.rows() == 3 && orthMatrix.cols() == 3, "Orthogonalization matrix should be 3x3");

   REAL x = 0.123, y = 0.234, z = 0.345;
   const REAL x0 = x, y0 = y, z0 = z;
   cell.FractionalToOrthonormalCoords(x, y, z);
   cell.OrthonormalToFractionalCoords(x, y, z);
   CheckNearAbs(x, x0, 1e-5, "Fractional/orthonormal round-trip failed for x");
   CheckNearAbs(y, y0, 1e-5, "Fractional/orthonormal round-trip failed for y");
   CheckNearAbs(z, z0, 1e-5, "Fractional/orthonormal round-trip failed for z");

   REAL mx = 1, my = 0, mz = 0;
   cell.MillerToOrthonormalCoords(mx, my, mz);
   cell.OrthonormalToMillerCoords(mx, my, mz);
   CheckNearAbs(mx, 1, 1e-4, "Miller/orthonormal round-trip failed for h");
}

// The registry keeps its objects alive, and only its owner can change the list.
void TestOwningObjRegistry()
{
   using namespace ObjCryst;
   auto a=make_ref<ScatteringPowerAtom>("C1","C");
   auto b=make_ref<ScatteringPowerAtom>("O1","O");
   {
      OwningObjRegistry<ScatteringPower> registry("Test");
      Check(registry.Add(*a) && registry.Add(*b), "Add two objects");
      Check(!registry.Add(*a) && registry.GetNb()==2 && a->ref_count()==2, "An object is only added once");
      ObjRegistry<ScatteringPower> &view=registry;
      int rejected=0;
      try { view.Register(*a); } catch(const ObjCrystException&) { ++rejected; }
      try { view.DeRegister(*a); } catch(const ObjCrystException&) { ++rejected; }
      try { view.DeRegister("C1"); } catch(const ObjCrystException&) { ++rejected; }
      try { view.DeRegisterAll(); } catch(const ObjCrystException&) { ++rejected; }
      Check(rejected==4 && view.GetNb()==2, "Only the owner can change the list");

      ObjCryst::ref<ScatteringPower> removed=registry.Remove(*a);
      Check(removed.get()==a.get() && a->ref_count()==2 && registry.GetNb()==1, "Remove gives the reference");
      removed.reset();
      Check(!registry.Remove(*a) && a->ref_count()==1, "Remove an object which is not listed");
      Check(&registry.GetObj(0)==b.get() && b->ref_count()==2, "The other object is still there");
      registry.Clear();
      Check(registry.GetNb()==0 && b->ref_count()==1, "Clear releases all the objects");
      registry.Add(*b);
   }
   Check(b->ref_count()==1, "The destructor releases the objects");
}

// A retained scatterer remains usable after both removal and parent destruction.
void TestCrystalRetainedScatterer()
{
   using namespace ObjCryst;
   auto c=MakePbso4Crystal();
   ObjCryst::ref<Atom> o3(dynamic_cast<Atom*>(&c->GetScatt("O3")));
   ObjCryst::ref<const ScatteringPower> power(&o3->GetScatteringPower());
   Check(o3->ref_count()==2, "Crystal and caller each own one reference");
   c->AddScatterer(o3.get());
   Check(o3->ref_count()==2, "Duplicate add must not retain twice");
   bool rejected=false;
   try { c->RemoveScatteringPower(const_cast<ScatteringPower*>(power.get())); }
   catch(const ObjCrystException&) { rejected=true; }
   Check(rejected, "Cannot remove scattering power used by an attached scatterer");
   // Public registry must not bypass owner detachment.
   rejected=false;
   try { c->GetScattererRegistry().DeRegister(*o3); }
   catch(const ObjCrystException&) { rejected=true; }
   Check(rejected && c->GetNbScatterer()==5, "Mutation of owner-managed registry prevented");
   Crystal other;
   rejected=false;
   try { other.AddScatterer(o3.get()); }
   catch(const ObjCrystException&) { rejected=true; }
   Check(rejected, "Cannot attach a scatterer to two crystals");
   c->RemoveScatterer(o3.get());
   Check(o3->ref_count()==1 && !o3->IsInCrystal(), "Remove releases just one ref");
   Check(&o3->GetCrystal()==c.get(), "A removed scatterer still knows its crystal");
   other.AddScatterer(o3.get());
   Check(o3->IsInCrystal() && &o3->GetCrystal()==&other, "A removed scatterer can be added to another crystal");
   other.RemoveScatterer(o3.get());
   c->AddScatterer(o3.get());
   auto copy=make_ref<Atom>(*o3);
   Check(o3->IsInCrystal() && !copy->IsInCrystal() && copy->HasCrystal(), "A copy knows the crystal but is not in it");
   other.AddScatterer(copy.get());
   Check(copy->IsInCrystal() && c->GetNbScatterer()==5, "A copy can be added to another crystal");
   c->RemoveScatterer(o3.get());
   c.reset();
   Check(!o3->HasCrystal() && !o3->IsInCrystal(), "The crystal was deleted");
   Check(o3->GetName()=="O3" && power->GetName()=="O", "Detached atom and power remain alive");
   Check(&o3->GetScatteringPower()==power.get(), "Atom retains its own dependency");
   o3->SetX(.22);
   CheckNearAbs(o3->GetX(),.22,1e-6,"Detached atom coordinates remain usable");
   rejected=false;
   try { o3->GetCrystal(); }
   catch(const ObjCrystException&) { rejected=true; }
   Check(rejected, "GetCrystal() throws once the crystal is deleted");
   power.reset(); // the atom now owns the last reference
   Check(o3->GetScatteringPower().GetSymbol()=="O", "Atom keeps power after external ref release");
}

void TestCrystalConnectAtomsRetained()
{
   using namespace ObjCryst;
   auto spC=make_ref<ScatteringPowerAtom>("C","C");
   auto c=make_ref<Crystal>(10,10,10,"P1");
   c->AddScatteringPower(spC.get());
   ObjCryst::ref<Atom> atoms[] = {make_ref<Atom>(0.10,0.10,0.10,"C1",spC.get()),
                        make_ref<Atom>(0.25,0.10,0.10,"C2",spC.get()),
                        make_ref<Atom>(0.25,0.25,0.10,"C3",spC.get())};
   for(auto& a:atoms) c->AddScatterer(a.get());
   c->ConnectAtoms();
   Check(c->GetNbScatterer()==1,"ConnectAtoms replaces atoms by a Molecule");
   auto* mol=dynamic_cast<Molecule*>(&c->GetScatt(0));
   Check(mol && mol->GetNbComponent()==3,"ConnectAtoms creates a 3-atom molecule");
   Check(mol->GetBondList().size()==2 && mol->GetBondAngleList().size()==1,
         "ConnectAtoms adds the bonds and angle for a three-atom chain");
   CheckNearAbs(mol->GetBondAngleList().front()->GetAngle(),M_PI/2,1e-4,
                "ConnectAtoms preserves the right angle");
   for(auto& a:atoms)
      Check(a->ref_count()==1 && !a->IsInCrystal() && a->GetName().size()==2,
            "External atom survives ConnectAtoms, but is not in the crystal");
   // A removed molecule can still be used as long as the crystal exists
   const ObjCryst::ref<Scatterer> keptMol(mol);
   c->RemoveScatterer(mol);
   Check(!mol->IsInCrystal() && mol->GetScatteringComponentList().GetNbComponent()==3,"Removed molecule is still usable");
   c.reset();
   for(auto& a:atoms)
      Check(&a->GetScatteringPower()==spC.get(),"Detached atom retains dependency");
}

void TestScatteringPowerAtomUnknownSymbol()
{
   // The previous scattering factor used to be deleted twice
   using namespace ObjCryst;
   const auto power=make_ref<ScatteringPowerAtom>("C","C");
   power->Init("unknown","Zz",1);
   Check(power->GetSymbol()=="H","An unknown symbol should be replaced by H");
   CheckNearAbs(power->GetForwardScatteringFactor(RAD_XRAY),1,1e-2,"Scattering factor of H");
   power->Init("O","O",1);
   CheckNearAbs(power->GetForwardScatteringFactor(RAD_XRAY),8,2e-2,"Scattering factor of O");
}

void TestCrystalXMLInputRetained()
{
   using namespace ObjCryst;
   std::stringstream xml;
   MakePbso4Crystal()->XMLOutput(xml,0);
   auto restored=make_ref<Crystal>();
   auto reload=[&](){
      std::stringstream is(xml.str());
      XMLCrystTag tag(is);
      restored->XMLInput(is,tag);
   };
   reload();
   ObjCryst::ref<Atom> old(dynamic_cast<Atom*>(&restored->GetScatt("O3")));
   ObjCryst::ref<const ScatteringPower> power(&old->GetScatteringPower());
   reload();
   Check(restored->GetNbScatterer()==5,"Reload restores five atoms");
   Check(&restored->GetScatt("O3")!=old.get() && !old->IsInCrystal(),"Old atom was removed");
   Check(old->GetScatteringPower().GetSymbol()=="O","Old power retained by old atom");
   // Everything must be read from the XML, even if the previous scattering power is equivalent
   ObjCryst::ref<ScatteringPower> previous(&restored->GetScatteringPower("O"));
   const float red=previous->GetColourRGB()[0];
   const bool fixed=previous->GetPar("Biso").IsFixed();
   previous->SetColour(red>0.5f ? 0.f : 1.f,0.f,0.f);
   previous->GetPar("Biso").SetIsFixed(!fixed);
   reload();
   const ScatteringPower &reloaded=restored->GetScatteringPower("O");
   Check(&reloaded!=previous.get(),"Reload replaces the scattering powers");
   CheckNearAbs(reloaded.GetColourRGB()[0],red,1e-3,"Reload restores the colour");
   Check(reloaded.GetPar("Biso").IsFixed()==fixed,"Reload restores the fixed flag");
   restored.reset();
   Check(old->GetScatteringPower().GetSymbol()=="O" && previous->GetSymbol()=="O","Previous scattering powers survive root deletion");
}

void TestWeakRef()
{
   using namespace ObjCryst;
   weak_ref<Crystal> none;
   Check(!none && none.get()==nullptr,"A default weak reference is null");
   auto c=make_ref<Crystal>(10,10,10,"P1");
   weak_ref<Crystal> w=c->GetWeakRef(), w2=w;
   Check(w && w.get()==c.get() && w2.get()==c.get(),"A weak reference gives the object");
   Check(c->ref_count()==1,"A weak reference does not keep the object alive");
   w2.reset();
   Check(!w2 && w,"reset() only changes one weak reference");
   {
      const Crystal copy(*c);
      Check(w.get()==c.get(),"A copy of the object does not change the weak reference");
   }
   Check(w.get()==c.get(),"The deletion of a copy does not change the weak reference");
   c.reset();
   Check(!w && w.get()==nullptr,"A weak reference is null after the deletion");
   {
      Crystal local;
      w=local.GetWeakRef();
      Check(w.get()==&local,"Weak reference to a Crystal on the stack");
   }
   Check(!w,"The weak reference to a Crystal on the stack expires");
   WeakRefSource source;
   int value=1;
   weak_ref<int> i(value,source);
   WeakRefSource copy(source);
   copy=source;
   copy.Expire();
   Check(i.get()==&value,"The copy of a source is independent");
   source.Expire();
   Check(!i && !weak_ref<int>(value,source),"Expire() makes all weak references null");
}

void TestCrystalContext()
{
   using namespace ObjCryst;
   auto sp=make_ref<ScatteringPowerAtom>("C","C");
   auto a=make_ref<Atom>(0,0,0,"C1",sp.get());
   {
      Crystal c;
      a->SetCrystal(c); // Context without membership.
      Check(a->HasCrystal(),"Unattached construction context is live");
   }
   Check(!a->HasCrystal(),"Unattached context token expires on Crystal destruction");
   auto c=make_ref<Crystal>();
   c->AddScatteringPower(sp.get());
   c->AddScatterer(a.get());
   c.reset(); // no explicit removal
   Check(!a->HasCrystal() && a->GetScatteringPower().GetName()=="C","Root destruction detaches surviving child");
}

void TestCrystalParameterTeardown()
{
   using namespace ObjCryst;
   class TeardownObserverAtom : public Atom
   {
      public:
         TeardownObserverAtom(const ScatteringPower& power, const RefinablePar& lattice,
                              bool& sawInvalidatedLattice)
            : Atom(0.1,0.2,0.3,"C1",&power), mLattice(lattice),
              mSawInvalidatedLattice(sawInvalidatedLattice) {}

         ~TeardownObserverAtom() override
         {
            mSawInvalidatedLattice=(mLattice.GetPointer()==nullptr);
         }
      private:
         const RefinablePar& mLattice;
         bool& mSawInvalidatedLattice;
   };

   auto crystal=make_ref<Crystal>(10,10,10,"P1");
   auto power=make_ref<ScatteringPowerAtom>("C","C");
   ObjCryst::ref<RefinablePar> lattice(&crystal->GetPar("a"));
   ObjCryst::ref<RefinablePar> displacement(&power->GetPar("B11"));
   bool sawInvalidatedLattice=false;
   auto atom=make_ref<TeardownObserverAtom>(*power,*lattice,sawInvalidatedLattice);
   ObjCryst::ref<RefinablePar> position(&atom->GetPar("x"));
   crystal->AddScatterer(atom.get());
   atom.reset();

   lattice->SetValue(12);
   CheckNearAbs(crystal->GetLatticePar(0),12,1e-6,"Retained lattice parameter can edit the live cell");
   CheckNearAbs(position->GetValue(),0.1,1e-6,"Retained position parameter can read the live atom");
   crystal.reset();

   Check(sawInvalidatedLattice,"Crystal must invalidate its parameters before releasing its children");
   Check(position->GetPointer()==nullptr,"Retained position parameter expires with the atom");
   Check(displacement->GetPointer()!=nullptr,"A surviving scattering power keeps its parameters live");
   power.reset();
   Check(displacement->GetPointer()==nullptr,"Retained displacement parameter expires with its owner");
}

void TestZScattererRetainedChildren()
{
   using namespace ObjCryst;
   auto c=make_ref<Crystal>(10,10,10,"P1");
   auto power=make_ref<ScatteringPowerAtom>("C","C");
   c->AddScatteringPower(power.get());
   auto z=make_ref<ZScatterer>("Z",*c);
   z->AddAtom("C1",power.get(),0,1.4,0,M_PI,0,0,1);
   z->AddAtom("C2",power.get(),0,1.4,0,M_PI,0,0,1);
   z->AddAtom("C3",power.get(),1,1.4,0,1.9,0,0,1);
   c->AddScatterer(z.get());
   ObjCryst::ref<ZAtom> atom(*z->GetZAtomRegistry().begin());
   ObjCryst::ref<RefinablePar> bondLength(&z->GetPar("Length0-0"));
   Check(atom->ref_count()==2 && atom->HasZScatterer(),"ZAtom shares count with parent");
   CheckNearAbs(bondLength->GetValue(),atom->GetZBondLength(),1e-6,"Bond parameter reads the live ZAtom");
   auto gsp=make_ref<GlobalScatteringPower>(*z);
   const REAL sf=gsp->GetForwardScatteringFactor(RAD_XRAY);
   Check(sf>0,"Global power has an independent copy of the ZScatterer");
   // The global copy and the retained atom keep their required powers alive.
   c.reset();
   z.reset();
   power.reset();
   Check(bondLength->GetPointer()==nullptr,"The parent's bond parameter expires even if the ZAtom survives");
   Check(!atom->HasZScatterer() && atom->GetScatteringPower()->GetSymbol()=="C",
         "Retained ZAtom detached and dependency alive");
   atom->SetZBondLength(1.7);
   CheckNearAbs(atom->GetZBondLength(),1.7,1e-6,"Detached ZAtom remains editable");
   bool rejected=false;
   try { atom->GetZScatterer(); } catch(const ObjCrystException&) { rejected=true; }
   Check(rejected,"Detached ZAtom parent getter fails safely");
   CheckNearAbs(gsp->GetForwardScatteringFactor(RAD_XRAY),sf,1e-6,
                "Global power still functional after original crystal destroyed");
}

} // namespace

int main(int argc, char* argv[])
{
   if(argc != 2)
   {
      std::cerr << "Usage: api_crystal <test-case>" << std::endl;
      return 2;
   }

   const std::string testName = argv[1];

   if(testName == "scattering-power-atom") TestScatteringPowerAtom();
   else if(testName == "crystal-atom") TestCrystalAndAtom();
   else if(testName == "crystal-scatterer-management") TestCrystalScattererManagement();
   else if(testName == "unitcell-geometry") TestUnitCellGeometry();
   else if(testName == "owning-registry") TestOwningObjRegistry();
   else if(testName == "weak-ref") TestWeakRef();
   else if(testName == "crystal-retained-scatterer") TestCrystalRetainedScatterer();
   else if(testName == "crystal-connectatoms-retained") TestCrystalConnectAtomsRetained();
   else if(testName == "scatteringpoweratom-unknown-symbol") TestScatteringPowerAtomUnknownSymbol();
   else if(testName == "crystal-xmlinput-retained") TestCrystalXMLInputRetained();
   else if(testName == "crystal-context") TestCrystalContext();
   else if(testName == "crystal-parameter-teardown") TestCrystalParameterTeardown();
   else if(testName == "zscatterer-retained") TestZScattererRetainedChildren();
   else
   {
      std::cerr << "Unknown test case: " << testName << std::endl;
      return 2;
   }

   return 0;
}
