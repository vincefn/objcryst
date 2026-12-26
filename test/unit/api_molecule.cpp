// Extended unit tests for the ObjCryst::Molecule class.
#include <algorithm>
#include <cmath>
#include <iostream>
#include <set>
#include <string>
#include <sstream>

#include "ObjCryst/ObjCryst/Crystal.h"
#include "ObjCryst/ObjCryst/Molecule.h"
#include "ObjCryst/ObjCryst/ScatteringPower.h"

#include "test_common.h"

using namespace objcryst_test;

namespace
{

ObjCryst::Molecule MakeWaterLikeMolecule(ObjCryst::Crystal& c)
{
   using namespace ObjCryst;
   auto* spO = new ScatteringPowerAtom("O", "O", 1.0);
   c.AddScatteringPower(spO);
   Molecule m(c, "water-like");
   m.AddAtom(0.0, 0.0, 0.0, spO, "O1", false);
   m.AddAtom(1.0, 0.0, 0.0, spO, "O2", false);
   m.AddAtom(0.0, 1.0, 0.0, spO, "O3", false);
   return m;
}

void TestMoleculeAtomsAndBonds()
{
   using namespace ObjCryst;
   Crystal c(10, 10, 10, "P1");
   Molecule m = MakeWaterLikeMolecule(c);
   Check(m.GetAtomList().size() == 3, "Molecule atom insertion failed");

   m.AddBond(m.GetAtom(0), m.GetAtom(1), 1.0, 0.01, 0.02, 1.0, false);
   Check(m.GetBondList().size() == 1, "Molecule bond insertion failed");
   Check(m.FindBond(m.GetAtom(0), m.GetAtom(1)) != m.GetBondList().end(), "Molecule bond lookup failed");

   const REAL length = GetBondLength(m.GetAtom(0), m.GetAtom(1));
   CheckNearAbs(length, 1.0, 1e-4, "GetBondLength should return the Euclidean distance between atoms");
}

void TestMoleculeAnglesAndDihedrals()
{
   using namespace ObjCryst;
   Crystal c(10, 10, 10, "P1");
   Molecule m = MakeWaterLikeMolecule(c);
   m.AddAtom(1.0, 1.0, 0.0, &m.GetAtom(0).GetScatteringPower(), "O4", false);

   m.AddBond(m.GetAtom(0), m.GetAtom(1), 1.0, 0.01, 0.02, 1.0, false);
   m.AddBond(m.GetAtom(0), m.GetAtom(2), 1.0, 0.01, 0.02, 1.0, false);
   m.AddBondAngle(m.GetAtom(1), m.GetAtom(0), m.GetAtom(2), 90.0, 1.0, 1.0, false);
   Check(m.GetBondAngleList().size() == 1, "Molecule bond-angle insertion failed");
   Check(m.FindBondAngle(m.GetAtom(1), m.GetAtom(0), m.GetAtom(2)) != m.GetBondAngleList().end(),
        "Molecule bond-angle lookup failed");

   const REAL angle = GetBondAngle(m.GetAtom(1), m.GetAtom(0), m.GetAtom(2));
   CheckNearAbs(angle * RAD2DEG, 90.0, 1e-2, "GetBondAngle should return 90 degrees for orthogonal bonds");

   m.AddBond(m.GetAtom(2), m.GetAtom(3), 1.0, 0.01, 0.02, 1.0, false);
   m.AddDihedralAngle(m.GetAtom(1), m.GetAtom(0), m.GetAtom(2), m.GetAtom(3), 0.0, 1.0, 1.0, false);
   Check(m.GetDihedralAngleList().size() == 1, "Molecule dihedral-angle insertion failed");
}

void TestMoleculeFormulaAndLogLikelihood()
{
   using namespace ObjCryst;
   Crystal c(10, 10, 10, "P1");
   Molecule m = MakeWaterLikeMolecule(c);
   m.AddBond(m.GetAtom(0), m.GetAtom(1), 1.0, 0.01, 0.02, 1.0, false);
   Check(!m.GetFormula().empty(), "Molecule formula should not be empty");
   // With no restraint violation, the log-likelihood (penalty) should be finite and near zero.
   const REAL llk = m.GetLogLikelihood();
   Check(std::isfinite(llk), "Molecule log-likelihood should be finite");
   Check(llk >= 0, "Molecule log-likelihood (restraint cost) should be non-negative");
}

void TestMoleculeRetainedChildren()
{
   using namespace ObjCryst;
   Crystal c(10, 10, 10, "P1");
   ObjCryst::ref<MolAtom> atom;
   ObjCryst::ref<MolBond> bond;
   ObjCryst::ref<MolBondAngle> angle;
   ObjCryst::ref<MolDihedralAngle> dihedral;
   ObjCryst::ref<RigidGroup> group;
   ObjCryst::ref<RefinablePar> removedCoordinate, remainingCoordinate;
   {
      Molecule m = MakeWaterLikeMolecule(c);
      m.AddAtom(1.,1.,1.,&m.GetAtom(0).GetScatteringPower(),"O4",false);
      m.AddBond(m.GetAtom(0),m.GetAtom(1),1.,0.01,0.02,1.,false);
      m.AddBondAngle(m.GetAtom(1),m.GetAtom(0),m.GetAtom(2),M_PI/2,0.1,0.05,false);
      m.AddDihedralAngle(m.GetAtom(1),m.GetAtom(0),m.GetAtom(2),m.GetAtom(3),0.0,0.1,0.05,false);
      RigidGroup temp;
      temp.insert(&m.GetAtom(0));
      temp.insert(&m.GetAtom(1));
      m.AddRigidGroup(temp,false);
      temp.clear();
      atom.reset(&m.GetAtom(0));
      bond.reset(m.GetBondList().front());
      angle.reset(m.GetBondAngleList().front());
      dihedral.reset(m.GetDihedralAngleList().front());
      group.reset(m.GetRigidGroupList().front());
      Check(atom->ref_count()==6,"Atom held by molecule, bond, angle, dihedral, group and external ref");
      Check(group->ref_count()==2,"Group held by molecule and external reference");
      removedCoordinate=&m.GetPar(&atom->X());
      remainingCoordinate=&m.GetPar(&m.GetAtom(1).X());
      const std::string removedName=removedCoordinate->GetName();
      const auto saved=m.CreateParamSet("topology test");
      m.RemoveAtom(*atom);
      Check(removedCoordinate->ref_count()==1 && !removedCoordinate->GetPointer(),
            "Atom removal drops membership and invalidates the coordinate");
      Check(removedCoordinate->GetName()==removedName,"Removed coordinate retains its name");
      bool staleSet=false;
      try {m.RestoreParamSet(saved);} catch(const ObjCrystException&) {staleSet=true;}
      Check(staleSet,"Old snapshot cannot restore a changed parameter list");
      m.SaveParamSet(saved);
      m.RestoreParamSet(saved);
      Check(m.GetAtomList().size()==3,"RemoveAtom updates membership");
      Check(m.GetBondList().empty() && m.GetBondAngleList().empty() && m.GetDihedralAngleList().empty(),
            "RemoveAtom detaches incident restraints");
      Check(&atom->GetMolecule()==&m && &bond->GetMolecule()==&m && &angle->GetMolecule()==&m &&
            &dihedral->GetMolecule()==&m,"Removed parts still know their molecule");
      // The atoms of removed restraints can be changed
      bond->SetAtom1(*atom);
      dihedral->SetAtom1(m.GetAtom(0));
      dihedral->SetAtom1(*atom);
      dihedral->SetAtom1(angle->GetAtom1());
      Check(group->count(atom.get())==0 && group->size()==1,"Active group has no removed atom");
      Check(atom->ref_count()==4,"Only external ref and detached restraints keep old atom alive");
      CheckNearAbs(bond->GetLength(),1.,1e-4,"Retained bond geometry");
      Check(m.GetConnectivityTable().count(atom.get())==0,"Removed atom not in rebuilt connectivity");
      Check(std::isfinite(m.GetLogLikelihood()),"Active molecule cost remains valid");
      m.RemoveRigidGroup(*group,false);
      Check(group->ref_count()==1 && group->size()==1,"Detached group retains its atoms");
      Check(group->insert(atom.get()).second && group->erase(atom.get())==1,"A removed group can use any atom");
      m.AddRigidGroup(*group,false);
      RigidGroup other;
      other.insert(&m.GetAtom(1));
      other.insert(&m.GetAtom(2));
      const RefinableObjClock groupClock=m.GetRigidGroupClock();
      *(m.GetRigidGroupList().front())=other;
      Check(*(m.GetRigidGroupList().front())==other && groupClock<m.GetRigidGroupClock(),"Replace the atoms of a group");
   }
   Check(!remainingCoordinate->GetPointer() && !remainingCoordinate->GetName().empty(),
         "Molecule destruction expires surviving coordinate parameters and retains metadata");
   Check(!atom->HasMolecule() && !bond->GetAtom2().HasMolecule(),"Molecule destruction detaches surviving atoms");
   Check(!angle->HasMolecule() && !dihedral->HasMolecule(),"Retained restraints remain detached");
   atom->SetX(-1.);
   atom->SetName("detached");
   atom->SetOccupancy(.7);
   CheckNearAbs(bond->GetLength(),2.,1e-4,"Detached atom mutation updates retained bond geometry");
   Check(std::isfinite(angle->GetAngle()) && std::isfinite(dihedral->GetAngle()),"Detached restraint geometry");
   Check(std::isfinite(bond->GetLogLikelihood()) && std::isfinite(angle->GetLogLikelihood()) &&
         std::isfinite(dihedral->GetLogLikelihood()),"Detached likelihood");
   Check(atom->GetName()=="detached","Detached atom rename");
   bool threw=false;
   try {atom->GetMolecule();} catch(const ObjCrystException&) {threw=true;}
   Check(threw,"Detached parent access throws");
   Check(group->size()==1 && !(*group->begin())->HasMolecule(),"Detached group owns independently usable atom");
   group->clear();
   Check(group->empty() && group->GetName().empty(),"Detached group supports set operations");
   bond.reset();
   angle.reset();
   dihedral.reset();
   Check(atom->ref_count()==1,"Releasing detached restraints drops their atom references");
}

void TestMoleculeParentExpiry()
{
   using namespace ObjCryst;
   Crystal c(10,10,10,"P1");
   ObjCryst::ref<MolAtom> a, unattached;
   ObjCryst::ref<MolBond> b;
   {
      Molecule m(c,"expiry");
      m.AddAtom(0.,0.,0.,nullptr,"A",false);
      m.AddAtom(1.,0.,0.,nullptr,"B",false);
      m.AddAtom(0.,1.,0.,nullptr,"C",false);
      a.reset(&m.GetAtom(0));
      unattached=make_ref<MolAtom>(0.,0.,0.,nullptr,"outside",m);
      m.AddBond(m.GetAtom(0),m.GetAtom(1),1.,0.1,.05,1.,false);
      b.reset(m.GetBondList().front());
      b->SetAtom2(m.GetAtom(2));
      Check(m.GetAtom(1).ref_count()==1 && m.GetAtom(2).ref_count()==2,"Rewire releases old atom");
      Check(m.GetConnectivityTable().at(&m.GetAtom(0)).count(&m.GetAtom(2))==1,"Rewire rebuilds connectivity");
      MolAtom copy(*a);
      Check(&copy.GetMolecule()==&m && copy.ref_count()==0 && m.GetAtomList().size()==3,
            "Atom copy knows the molecule but is not in it");
   }
   Check(!a->HasMolecule() && !unattached->HasMolecule() && !b->HasMolecule(),
         "Destruction invalidates parent links even for unattached children");
   unattached->SetY(2.);
   b->SetFreeTorsion(true);
   CheckNearAbs(b->GetLength(),1.,1e-4,"Retained bond remains usable after parent destruction");
   Check(a->IsDummy(),"Dummy remains dummy");
}

// A retained atom owns the scattering power it needs, independent of both
// the molecule and crystal registry that originally provided it.
void TestMoleculeRetainedScatteringPower()
{
   using namespace ObjCryst;
   ObjCryst::ref<MolAtom> held;
   {
      Crystal c(10,10,10,"P1");
      auto* old=new ScatteringPowerAtom("old","Si",1.);
      c.AddScatteringPower(old);
      Molecule m(c,"power");
      m.AddAtom(0.,0.,0.,old,"Si1",false);
      held.reset(&m.GetAtom(0));
      Check(old->ref_count()>=2,"Crystal and molecule atom retain scattering power");
      m.RemoveAtom(*held);
      c.RemoveScatteringPower(old);
      Check(old->ref_count()==1,"Removed atom independently retains scattering power");
   }
   Check(held->GetScatteringPower().GetSymbol()=="Si","Power survives crystal and molecule destruction");
   auto next=make_ref<ScatteringPowerAtom>("next","O",1.);
   held->SetScatteringPower(*next);
   next.reset();
   Check(held->GetScatteringPower().GetSymbol()=="O" &&
         held->GetScatteringPower().ref_count()==1,"Detached power replacement uses native ownership");
}

void TestMoleculeReloadRetainedChildren()
{
   using namespace ObjCryst;
   Crystal c(10,10,10,"P1");
   Molecule m = MakeWaterLikeMolecule(c);
   m.AddBond(m.GetAtom(0),m.GetAtom(1),1.,.1,.05,1.,false);
   ObjCryst::ref<MolAtom> atom(&m.GetAtom(0));
   ObjCryst::ref<MolBond> bond(m.GetBondList().front());
   std::stringstream stream;
   m.XMLOutput(stream);
   XMLCrystTag tag(stream);
   m.XMLInput(stream,tag);
   Check(m.GetAtomList().size()==3 && m.GetBondList().size()==1,"Molecule XML replaces membership");
   Check(&m.GetAtom(0)!=atom.get() && m.GetBondList().front()!=bond.get(),"Reload creates new owned members");
   Check(atom->HasMolecule() && !(&bond->GetAtom1()==&m.GetAtom(0)),"Former members survive, with their former atoms");
   CheckNearAbs(bond->GetLength(),1.,1e-4,"Retained bond unaffected by reload");
   CheckNearAbs(m.GetBondList().front()->GetLength(),1.,1e-4,"Reload retains geometry");
}

ObjCryst::ref<ObjCryst::Molecule> MakeChain(ObjCryst::Crystal &c)
{
   using namespace ObjCryst;
   auto sp=make_ref<ScatteringPowerAtom>("C","C",1.0);
   c.AddScatteringPower(sp.get());
   auto m=make_ref<Molecule>(c,"chain");
   c.AddScatterer(m.get());
   const REAL y[]={0,1.4,1.4,2.8,2.8};
   for(int i=0;i<5;i++) m->AddAtom(1.0*i,y[i],0.3*i,sp.get(),"C"+std::to_string(i),false);
   for(int i=0;i<4;i++)
      m->AddBond(m->GetAtom(i),m->GetAtom(i+1),GetBondLength(m->GetAtom(i),m->GetAtom(i+1)),0.01,0.02,1.0,false);
   for(int i=0;i<3;i++)
      m->AddBondAngle(m->GetAtom(i),m->GetAtom(i+1),m->GetAtom(i+2),
                      GetBondAngle(m->GetAtom(i),m->GetAtom(i+1),m->GetAtom(i+2)),0.01,0.02,false);
   return m;
}

// Random moves of a molecule during a short optimization
void RandomMoves(ObjCryst::Molecule &m)
{
   m.BeginOptimization(true);
   for(int i=0;i<200;i++)
   {
      m.BeginGlobalOptRandomMove();
      m.GlobalOptRandomMove(0.5,ObjCryst::gpRefParTypeObjCryst);
   }
   m.EndOptimization();
}

void TestMoleculeMovesSetupOnce()
{
   auto c=ObjCryst::make_ref<ObjCryst::Crystal>(10,10,10,"P1");
   auto m=MakeChain(*c);
   std::ostringstream log;
   std::streambuf *old=std::cout.rdbuf(log.rdbuf());
   try {m->BeginOptimization();} catch(...) {std::cout.rdbuf(old);throw;}
   std::cout.rdbuf(old);
   m->EndOptimization();
   int nb=0;
   for(size_t p=log.str().find("Full MD atom group");p!=std::string::npos;p=log.str().find("Full MD atom group",p+1)) nb++;
   Check(nb==1,"The random moves should be set up only once");
}

// The random moves are built again after any change, also if the connectivity table was read since
void TestMoleculeMovesAfterChange()
{
   using namespace ObjCryst;
   auto c=make_ref<Crystal>(10,10,10,"P1");
   auto m=MakeChain(*c);
   std::ostringstream log;
   struct Quiet
   {
      std::streambuf *mpOld;
      Quiet(std::streambuf *p):mpOld(std::cout.rdbuf(p)){}
      ~Quiet(){std::cout.rdbuf(mpOld);}
   } quiet(log.rdbuf());
   // Without a ring, each bond has a mode, with the atoms of this bond
   auto isUpToDate=[&m]()
   {
      std::set<const MolBond*> modes;
      for(const auto &mode:m->GetStretchModeBondLengthList())
      {
         const auto pos=std::find(m->GetBondList().begin(),m->GetBondList().end(),mode.mpBond);
         if(pos==m->GetBondList().end()) return false;
         if(m->FindBond(*mode.mpAtom0,*mode.mpAtom1)!=pos) return false;
         modes.insert(mode.mpBond);
      }
      return modes.size()==m->GetBondList().size();
   };
   RandomMoves(*m);
   Check(isUpToDate(),"One mode for each bond");

   m->AddAtom(5.,4.2,1.5,&m->GetAtom(0).GetScatteringPower(),"C5",false);
   m->AddBond(m->GetAtom(4),m->GetAtom(5),1.5,0.01,0.02,1.0,false);
   m->GetConnectivityTable();
   RandomMoves(*m);
   Check(isUpToDate(),"Moves with the new atom");

   bool refused=false;
   m->BeginOptimization(true);
   try {m->RemoveAtom(m->GetAtom(5));} catch(const ObjCrystException&) {refused=true;}
   m->EndOptimization();
   Check(refused && m->GetAtomList().size()==6,"No atom is removed during an optimization");

   // The moves must not use the atoms and bonds which are deleted here
   m->RemoveAtom(m->GetAtom(5));
   m->GetConnectivityTable();
   m->OptimizeConformation(100);
   m->RandomizeConfiguration();
   Check(isUpToDate(),"RandomizeConfiguration() builds the moves");
   m->RemoveBond(*m->GetBondList().back());
   m->RandomizeConfiguration();
   RandomMoves(*m);
   Check(isUpToDate(),"Moves without the removed bond");

   m->GetBondList().back()->SetAtom2(m->GetAtom(4));
   m->GetConnectivityTable();
   RandomMoves(*m);
   Check(isUpToDate(),"Moves with the new atom of a bond");

   m->AddBond(m->GetAtom(2),m->GetAtom(0),1.5,0.01,0.02,1.0,false);
   m->BuildRingList();
   m->AddBond(m->GetAtom(3),m->GetAtom(4),1.5,0.01,0.02,1.0,false);
   m->BuildRingList();
   Check(m->mvRing.size()==1,"The ring is listed only once");
}

} // namespace

int main(int argc, char* argv[])
{
   if(argc != 2)
   {
      std::cerr << "Usage: api_molecule <test-case>" << std::endl;
      return 2;
   }

   const std::string testName = argv[1];

   if(testName == "molecule-atoms-bonds") TestMoleculeAtomsAndBonds();
   else if(testName == "molecule-angles-dihedrals") TestMoleculeAnglesAndDihedrals();
   else if(testName == "molecule-formula-loglikelihood") TestMoleculeFormulaAndLogLikelihood();
   else if(testName == "molecule-retained-children") TestMoleculeRetainedChildren();
   else if(testName == "molecule-parent-expiry") TestMoleculeParentExpiry();
   else if(testName == "molecule-retained-power") TestMoleculeRetainedScatteringPower();
   else if(testName == "molecule-reload-retained") TestMoleculeReloadRetainedChildren();
   else if(testName == "molecule-moves-setup-once") TestMoleculeMovesSetupOnce();
   else if(testName == "molecule-moves-after-change") TestMoleculeMovesAfterChange();
   else
   {
      std::cerr << "Unknown test case: " << testName << std::endl;
      return 2;
   }

   return 0;
}
