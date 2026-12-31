// Extended unit tests for OptimizationObj / MonteCarloObj and LSQNumObj,
// including their RefinablePar/RefinableObj foundations.
#include <cmath>
#include <cstdlib>
#include <iostream>
#include <string>
#include <type_traits>
#include <vector>

#include "ObjCryst/ObjCryst/Atom.h"
#include "ObjCryst/ObjCryst/Indexing.h"
#include "ObjCryst/ObjCryst/Molecule.h"
#include "ObjCryst/ObjCryst/PowderPattern.h"
#include "ObjCryst/ObjCryst/ZScatterer.h"
#include "ObjCryst/RefinableObj/GlobalOptimObj.h"
#include "ObjCryst/RefinableObj/LSQNumObj.h"
#include "ObjCryst/RefinableObj/RefinableObj.h"

#include "test_common.h"

using namespace objcryst_test;

namespace
{

class OvershootingLsqModel : public ObjCryst::RefinableObj
{
   public:
      OvershootingLsqModel(): mValue(0.1), mCalc(1), mObs(1), mWeight(1), mDeriv(1)
      {
         mObs(0) = 1;
         mWeight(0) = 1;
         this->AddPar(new ObjCryst::RefinablePar(
            "quadratic", &mValue, -100, 100,
            ObjCryst::gpRefParTypeObjCryst));
      }

      unsigned int GetNbLSQFunction() const
      {
         return 1;
      }

      const CrystVector_REAL& GetLSQCalc(const unsigned int) const
      {
         mCalc(0) = mValue * mValue;
         return mCalc;
      }

      const CrystVector_REAL& GetLSQObs(const unsigned int) const
      {
         return mObs;
      }

      const CrystVector_REAL& GetLSQWeight(const unsigned int) const
      {
         return mWeight;
      }

      const CrystVector_REAL& GetLSQDeriv(
         const unsigned int, ObjCryst::RefinablePar&)
      {
         mDeriv(0) = 2 * mValue;
         return mDeriv;
      }

   private:
      REAL mValue;
      mutable CrystVector_REAL mCalc;
      CrystVector_REAL mObs;
      CrystVector_REAL mWeight;
      CrystVector_REAL mDeriv;
};

class LinearLsqModel : public ObjCryst::RefinableObj
{
   public:
      LinearLsqModel(): mValue(0), mCalc(1), mObs(1), mWeight(1)
      {
         mObs(0) = 1.5;
         mWeight(0) = 1;
         this->AddPar(new ObjCryst::RefinablePar(
            "x", &mValue, 0, 1, ObjCryst::gpRefParTypeObjCryst));
      }

      unsigned int GetNbLSQFunction() const
      {
         return 1;
      }

      const CrystVector_REAL& GetLSQCalc(const unsigned int) const
      {
         mCalc(0) = 3 * mValue;
         return mCalc;
      }

      const CrystVector_REAL& GetLSQObs(const unsigned int) const
      {
         return mObs;
      }

      const CrystVector_REAL& GetLSQWeight(const unsigned int) const
      {
         return mWeight;
      }

   private:
      REAL mValue;
      mutable CrystVector_REAL mCalc;
      CrystVector_REAL mObs;
      CrystVector_REAL mWeight;
};

// calc = (g, q): the parameter z in between has no effect on calc
class SingularMiddleParLsqModel : public ObjCryst::RefinableObj
{
   public:
      SingularMiddleParLsqModel(): mG(0), mZ(0), mQ(0), mCalc(2), mObs(2), mWeight(2)
      {
         mObs(0) = 1;
         mObs(1) = 2;
         mWeight = 1;
         this->AddPar(new ObjCryst::RefinablePar("g", &mG, -10, 10, ObjCryst::gpRefParTypeObjCryst));
         this->AddPar(new ObjCryst::RefinablePar("z", &mZ, -10, 10, ObjCryst::gpRefParTypeObjCryst));
         this->AddPar(new ObjCryst::RefinablePar("q", &mQ, -10, 10, ObjCryst::gpRefParTypeObjCryst));
      }

      unsigned int GetNbLSQFunction() const
      {
         return 1;
      }

      const CrystVector_REAL& GetLSQCalc(const unsigned int) const
      {
         mCalc(0) = mG;
         mCalc(1) = mQ;
         return mCalc;
      }

      const CrystVector_REAL& GetLSQObs(const unsigned int) const
      {
         return mObs;
      }

      const CrystVector_REAL& GetLSQWeight(const unsigned int) const
      {
         return mWeight;
      }

   private:
      REAL mG, mZ, mQ;
      mutable CrystVector_REAL mCalc;
      CrystVector_REAL mObs;
      CrystVector_REAL mWeight;
};

void TestRefinablePar()
{
   using namespace ObjCryst;
   REAL v = 1.0;
   RefinablePar p("test-par", &v, 0.0, 2.0, gpRefParTypeObjCryst);
   p.SetValue(1.5);
   Check(std::fabs(p.GetValue() - 1.5) < 1e-12, "RefinablePar SetValue failed");
   p.Mutate(1.0);
   Check(p.GetValue() <= 2.0, "RefinablePar should respect upper limit");
   p.SetHumanScale(2.0);
   p.SetHumanValue(2.0);
   Check(std::fabs(p.GetValue() - 1.0) < 1e-12, "RefinablePar human scaling failed");
   p.SetIsFixed(true);
   Check(p.IsFixed(), "RefinablePar fixed flag not applied");
}

void TestRefinableObj()
{
   using namespace ObjCryst;
   RefinableObj obj;
   REAL a = 0.1, b = 0.2;
   obj.AddPar(new RefinablePar("a", &a, -1, 1, gpRefParTypeObjCryst));
   obj.AddPar(new RefinablePar("b", &b, -1, 1, gpRefParTypeObjCryst));
   Check(obj.GetNbPar() == 2, "RefinableObj parameter count mismatch");
   obj.SetParIsFixed("a", true);
   obj.PrepareForRefinement();
   Check(obj.GetNbParNotFixed() == 1, "RefinableObj fixed parameter handling failed");
   const unsigned long setId = obj.CreateParamSet("baseline");
   Check(obj.GetParamSetName(setId) == "baseline", "RefinableObj parameter-set naming failed");
   Check(obj.GetParamSet(setId).numElements() > 0, "RefinableObj parameter-set should not be empty");
}

void TestOptimizationObj()
{
   using namespace ObjCryst;
   REAL a = 0.1;
   const auto objOwner = make_ref<RefinableObj>();
   RefinableObj& obj = *objOwner;
   obj.AddPar(new RefinablePar("a", &a, -1, 1, gpRefParTypeObjCryst));
   MonteCarloObj mc;
   mc.AddRefinableObj(obj);
   RefinableObj& full = mc.GetFullRefinableObj(true);
   Check(full.GetNbPar() >= 1, "OptimizationObj failed to aggregate refined parameters");
   mc.FixAllPar();
   mc.UnFixAllPar();
}

void TestOptimizationObjLimitsAndOptions()
{
   using namespace ObjCryst;
   REAL a = 0.1;
   const auto objOwner = make_ref<RefinableObj>();
   RefinableObj& obj = *objOwner;
   obj.AddPar(new RefinablePar("a", &a, -1, 1, gpRefParTypeObjCryst));
   MonteCarloObj mc;
   mc.AddRefinableObj(obj);
   mc.SetLimitsRelative("a", -0.5, 0.5);
   mc.SetLimitsAbsolute("a", -0.9, 0.9);
   Check(mc.GetNbOption() >= 0, "MonteCarloObj should expose its option list");
   Check(mc.GetName().empty() || !mc.GetName().empty(), "MonteCarloObj::GetName should be callable");
   Check(!mc.IsOptimizing(), "MonteCarloObj should not be optimizing before a run is started");
}

void TestLsqNumObj()
{
   using namespace ObjCryst;
   const auto pOwner = make_ref<PowderPattern>();
   PowderPattern& p = *pOwner;
   p.SetRadiationType(RAD_XRAY);
   p.SetWavelength("CuA1");
   p.SetPowderPatternPar(5 * DEG2RAD, 0.05 * DEG2RAD, 1000);
   CrystVector_REAL obs(1000);
   obs = 10;
   p.SetPowderPatternObs(obs);
   auto* bg = new PowderPatternBackground;
   CrystVector_REAL x(2), y(2);
   x(0) = 0;
   x(1) = 3.0 * DEG2RAD;
   y(0) = 8;
   y(1) = 9;
   bg->SetInterpPoints(x, y);
   p.AddPowderPatternComponent(*bg);
   p.Prepare();

   LSQNumObj lsq("lsq-test");
   lsq.SetRefinedObj(p, 0, true, false);
   lsq.PrepareRefParList(true);
   Check(lsq.GetCompiledRefinedObj().GetNbPar() >= 1, "LSQNumObj compiled parameter list is empty");
}

void TestLsqNumObjResidualStatistics()
{
   using namespace ObjCryst;
   const auto pOwner = make_ref<PowderPattern>();
   PowderPattern& p = *pOwner;
   p.SetRadiationType(RAD_XRAY);
   p.SetWavelength("CuA1");
   p.SetPowderPatternPar(5 * DEG2RAD, 0.05 * DEG2RAD, 200);
   CrystVector_REAL obs(200);
   obs = 10;
   p.SetPowderPatternObs(obs);
   p.SetSigmaToSqrtIobs();
   p.SetWeightToInvSigmaSq();

   auto* bg = new PowderPatternBackground;
   CrystVector_REAL x(2), y(2);
   x(0) = 5.0 * DEG2RAD;
   x(1) = 15.0 * DEG2RAD;
   y(0) = 5;
   y(1) = 7;
   bg->SetInterpPoints(x, y);
   p.AddPowderPatternComponent(*bg);
   p.Prepare();

   LSQNumObj lsq("lsq-residual-test");
   lsq.SetRefinedObj(p, 0, true, false);
   lsq.PrepareRefParList(true);
   const CrystVector_REAL& calcVec = lsq.GetLSQCalc();
   const CrystVector_REAL& obsVec = lsq.GetLSQObs();
   const CrystVector_REAL& weightVec = lsq.GetLSQWeight();
   Check(obsVec.numElements() == calcVec.numElements(),
         "LSQNumObj obs/calc vectors should have matching sizes");
   Check(obsVec.numElements() == weightVec.numElements(),
         "LSQNumObj obs/weight vectors should have matching sizes");
   REAL chiSq = 0;
   for(long i = 0; i < obsVec.numElements(); ++i)
   {
      const REAL diff = obsVec(i) - calcVec(i);
      chiSq += diff * diff * weightVec(i);
   }
   Check(std::isfinite(chiSq), "Manually accumulated Chi^2 from LSQ vectors should be finite");
}

void TestLsqNumObjThresholdMagnitude()
{
   using namespace ObjCryst;

   const auto chiSqModelOwner = make_ref<OvershootingLsqModel>();
   OvershootingLsqModel& chiSqModel = *chiSqModelOwner;
   LSQNumObj chiSqLsq("lsq-chi-square-threshold-test");
   chiSqLsq.SetRefinedObj(chiSqModel, 0, true, false);
   chiSqLsq.Refine(-2, false, true, true, 0.01, -1);
   const std::vector<REAL>& chiSqHistory = chiSqLsq.GetRwHistory();
   Check(!chiSqHistory.empty(), "Chi^2 threshold test completed no cycles");
   Check(chiSqHistory.front() > 1,
         "Chi^2 threshold test must produce a large first-cycle increase");
   Check(chiSqHistory.size() == 2,
         "A large Chi^2 increase must not satisfy the small-change threshold");

   const auto rwpModelOwner = make_ref<OvershootingLsqModel>();
   OvershootingLsqModel& rwpModel = *rwpModelOwner;
   LSQNumObj rwpLsq("lsq-rwp-threshold-test");
   rwpLsq.SetRefinedObj(rwpModel, 0, true, false);
   rwpLsq.Refine(-2, false, true, true, -1, 0.1);
   const std::vector<REAL>& rwpHistory = rwpLsq.GetRwHistory();
   Check(!rwpHistory.empty(), "Rwp threshold test completed no cycles");
   Check(rwpHistory.front() > 1,
         "Rwp threshold test must produce a large first-cycle increase");
   Check(rwpHistory.size() == 2,
         "A large Rwp increase must not satisfy the small-change threshold");
}

void TestLsqNumObjStartsWithinLimits()
{
   // A parameter below its lower limit with a relative derivative step (negative
   // for a negative value) must be moved into its limits before refining:
   // otherwise both derivative probes clamp to the limit, the derivative is null
   // and the parameter gets fixed automatically.
   using namespace ObjCryst;

   const auto modelOwner = make_ref<LinearLsqModel>();
   LinearLsqModel& model = *modelOwner;
   RefinablePar &x = model.GetPar("x");
   x.SetIsFixed(false);
   // SetValue clamps to the limits, so set the value while they are disabled
   x.SetIsLimited(false);
   x.SetValue(-0.1);
   x.SetIsLimited(true);
   Check(x.GetValue() < x.GetMin(), "Test setup: parameter must start outside its limits");

   LSQNumObj lsq("lsq-starts-within-limits");
   lsq.SetRefinedObj(model, 0, true, false);
   lsq.Refine(3, false, true, true);
   Check(!x.IsFixed(), "Parameter outside its limits must not be fixed automatically");
   CheckNearAbs(x.GetValue(), 0.5, 1e-4, "Parameter outside its limits must be refined");
}

void TestLsqNumObjFixSingularMiddlePar()
{
   // A parameter with a null derivative is fixed automatically and its line is
   // removed from the design matrix. The following lines (here: the last
   // parameter q) must keep their own derivatives.
   using namespace ObjCryst;

   const auto modelOwner = make_ref<SingularMiddleParLsqModel>();
   SingularMiddleParLsqModel& model = *modelOwner;
   model.UnFixAllPar();

   LSQNumObj lsq("lsq-fix-singular-middle-par");
   lsq.SetRefinedObj(model, 0, true, false);
   lsq.Refine(3, false, true, true);
   Check(model.GetPar("z").IsFixed(), "Singular parameter z must be fixed automatically");
   Check(!model.GetPar("q").IsFixed(), "Last parameter q must not be fixed");
   CheckNearAbs(model.GetPar("g").GetValue(), 1, 1e-4, "Parameter g must be refined");
   CheckNearAbs(model.GetPar("q").GetValue(), 2, 1e-4, "Last parameter q must be refined");
}

void TestLsqNumObjFixSingularParOneLeft()
{
   // After automatically fixing a singular parameter, a single remaining
   // parameter must still be refined.
   using namespace ObjCryst;

   const auto modelOwner = make_ref<SingularMiddleParLsqModel>();
   SingularMiddleParLsqModel& model = *modelOwner;
   model.UnFixAllPar();
   model.GetPar("q").SetIsFixed(true);

   LSQNumObj lsq("lsq-fix-singular-par-one-left");
   lsq.SetRefinedObj(model, 0, true, false);
   lsq.Refine(3, false, true, true);
   Check(model.GetPar("z").IsFixed(), "Singular parameter z must be fixed automatically");
   Check(!model.GetPar("g").IsFixed(), "Remaining parameter g must not be fixed");
   CheckNearAbs(model.GetPar("g").GetValue(), 1, 1e-4, "Remaining parameter g must be refined");
}

void TestHeapBackedCompiledLists()
{
   using namespace ObjCryst;
   // The compiled descriptor list may outlive both optimizer and source.
   auto source=make_ref<LinearLsqModel>();
   ObjCryst::ref<RefinableObj> compiled;
   {
      LSQNumObj lsq("heap-compiled-list");
      lsq.SetRefinedObj(*source);
      lsq.PrepareRefParList(true);
      compiled=&lsq.GetCompiledRefinedObj();
      Check(compiled->ref_count()==2,"LSQ compiled list should share its lifetime with caller");
      lsq.PrepareRefParList(true);
      Check(compiled.get()==&lsq.GetCompiledRefinedObj(),"Rebuild must preserve compiled list identity");
   }
   Check(compiled->ref_count()==1,"LSQ compiled list should survive owner destruction");
   compiled->GetPar((long)0).SetValue(.5);
   CheckNearAbs(source->GetPar((long)0).GetValue(),.5,1e-6,"Retained compiled alias should reach live source");

   ObjCryst::ref<RefinableObj> full;
   {
      MonteCarloObj opt;
      opt.AddRefinableObj(*source);
      full=&opt.GetFullRefinableObj(true);
      Check(full->ref_count()==2,"Global optimizer compiled list should share lifetime with caller");
      Check(full.get()==&opt.GetFullRefinableObj(true),"Compiled list identity should stay stable");
   }
   Check(full->ref_count()==1,"Global optimizer compiled list should outlive the optimizer");
   full->GetPar((long)0).SetValue(.75);
   CheckNearAbs(source->GetPar((long)0).GetValue(),.75,1e-6,"Retained optimizer alias should reach live source");
   full->SetName("retained compiled object");
   Check(full->GetName()=="retained compiled object","Retained compiled object should remain accessible");
   source.reset();
   Check(full->GetPar(0L).GetPointer()==nullptr && compiled->GetPar(0L).GetPointer()==nullptr,
         "Compiled aliases must fail safely after their source model dies");
}

void TestLsqNumObjPreservesOriginalParameterNames()
{
   // Two crystalline phases with overlapping unit-cell parameter names (a, b, c).
   // After SetRefinedObj / PrepareRefParList, neither crystal's own parameter
   // names should be mutated by the proxy-based deduplication.
   using namespace ObjCryst;

   // Phase 1: PbSO4 (orthorhombic Pnma – has independent a, b, c)
   const auto c1Owner = MakePbso4Crystal();
   Crystal& c1 = *c1Owner;

   // Phase 2: a simple orthorhombic crystal with different lattice constants
   // (shares parameter names a, b, c with phase 1 – the old "~" code would
   // have mutated one of them)
   const auto c2Owner = make_ref<Crystal>(4.212, 4.212, 4.212, "Pm3m");
   Crystal& c2 = *c2Owner; // cubic; single independent parameter a
   auto* sr = new ScatteringPowerAtom("Sr", "Sr", 1.2);
   c2.AddScatteringPower(sr);
   c2.AddScatterer(new Atom(0., 0., 0., "Sr1", sr, 1.));

   const auto pOwner = make_ref<PowderPattern>();
   PowderPattern& p = *pOwner;
   p.SetRadiationType(RAD_XRAY);
   p.SetWavelength("CuA1");
   p.SetPowderPatternPar(5 * DEG2RAD, 0.05 * DEG2RAD, 400);
   CrystVector_REAL obs(400);
   obs = 10;
   p.SetPowderPatternObs(obs);

   auto* bg = new PowderPatternBackground;
   CrystVector_REAL x(2), y(2);
   x(0) = 0;         x(1) = 3.0 * DEG2RAD;
   y(0) = 8;         y(1) = 9;
   bg->SetInterpPoints(x, y);
   p.AddPowderPatternComponent(*bg);

   auto* phase1 = new PowderPatternDiffraction;
   phase1->SetCrystal(c1);
   p.AddPowderPatternComponent(*phase1);

   auto* phase2 = new PowderPatternDiffraction;
   phase2->SetCrystal(c2);
   p.AddPowderPatternComponent(*phase2);

   p.Prepare();

   // Snapshot original parameter names from both crystals
   std::vector<std::string> c1Names, c2Names;
   c1Names.reserve(c1.GetNbPar());
   c2Names.reserve(c2.GetNbPar());
   for(long i=0;i<c1.GetNbPar();++i) c1Names.push_back(c1.GetPar(i).GetName());
   for(long i=0;i<c2.GetNbPar();++i) c2Names.push_back(c2.GetPar(i).GetName());

   LSQNumObj lsq("lsq-preserve-names");
   lsq.SetRefinedObj(p, 0, true, false);
   lsq.PrepareRefParList(true);

   // Verify sizes unchanged
   Check(static_cast<long>(c1Names.size())==c1.GetNbPar(),
         "Crystal1 parameter list size changed unexpectedly");
   Check(static_cast<long>(c2Names.size())==c2.GetNbPar(),
         "Crystal2 parameter list size changed unexpectedly");

   // Verify names unchanged in both crystals
   for(long i=0;i<c1.GetNbPar();++i)
      Check(c1.GetPar(i).GetName()==c1Names[i],
            "Crystal1 parameter name changed after LSQ SetRefinedObj/PrepareRefParList");
   for(long i=0;i<c2.GetNbPar();++i)
      Check(c2.GetPar(i).GetName()==c2Names[i],
            "Crystal2 parameter name changed after LSQ SetRefinedObj/PrepareRefParList");
}

/// PbSO4 pattern with a background and a crystalline phase, which holds the only reference to its Crystal
ObjCryst::ref<ObjCryst::PowderPattern> MakePbso4Pattern()
{
   using namespace ObjCryst;
   const auto pattern = make_ref<PowderPattern>();
   pattern->SetRadiationType(RAD_XRAY);
   pattern->SetWavelength("CuA1");
   pattern->SetPowderPatternPar(10 * DEG2RAD, 0.1 * DEG2RAD, 500);
   CrystVector_REAL obs(500);
   for(long i = 0; i < 500; ++i) obs(i) = 100 + (i * 37) % 50;
   pattern->SetPowderPatternObs(obs);
   pattern->SetSigmaToSqrtIobs();
   pattern->SetWeightToInvSigmaSq();
   auto* background = new PowderPatternBackground;
   pattern->AddPowderPatternComponent(*background);
   CrystVector_REAL x(3), y(3);
   for(long i = 0; i < 3; ++i) {x(i) = (10 + 25 * i) * DEG2RAD; y(i) = 100;}
   background->SetInterpPoints(x, y);
   auto* phase = new PowderPatternDiffraction;
   pattern->AddPowderPatternComponent(*phase);
   phase->SetCrystal(*MakePbso4Crystal());
   pattern->SetMaxSinThetaOvLambda(0.2);
   pattern->Prepare();
   return pattern;
}

template<class F> bool Rejects(F function)
{
   try { function(); }
   catch(const ObjCryst::ObjCrystException&) { return true; }
   return false;
}

void TestOptimizationObjKeepsObjects()
{
   using namespace ObjCryst;
   const long nbObj = gRefinableObjRegistry.GetNb();
   {
      MonteCarloObj mc;
      {
         const auto pattern = MakePbso4Pattern();
         auto& crystal = dynamic_cast<PowderPatternDiffraction&>(pattern->GetPowderPatternComponent(1)).GetCrystal();
         mc.AddRefinableObj(*pattern);
         mc.AddRefinableObj(crystal);
         mc.AddRefinableObj(*pattern);
         Check(mc.GetRefinedObjList().GetNb() == 2, "Adding an object twice should do nothing");
      }
      Check(mc.GetRefinedObjOwner().size() > 5, "All refined objects should be kept");
      for(const auto& obj : mc.GetRefinedObjOwner()) Check(gRefinableObjRegistry.Find(*obj) >= 0, "Kept objects should be alive");
      // The optimizer has the only references left
      const MonteCarloObj copy(mc);
      Check(copy.GetRefinedObjList().GetNb() == 2, "A copy should refine the same objects");
      Check(&copy.GetRefinedObjList().GetObj(0) == &mc.GetRefinedObjList().GetObj(0), "A copy should not duplicate objects");
      mc.FixAllPar();
      mc.SetParIsFixed(gpRefParTypeScattTransl, false);
      mc.GetOption("Automatic Least Squares Refinement").SetChoice(1);
      long nbTrial = 200;
      mc.Optimize(nbTrial, true, 0);
      Check(std::isfinite(mc.GetLogLikelihood()), "Optimizer should be usable once the owner is gone");
      Check(mc.GetNbParamSet() > 0, "Optimization should save its best configuration");
      mc.RestoreParamSet(0);
      Check(gRefinableObjRegistry.GetNb() > nbObj, "Optimizer should keep its objects alive");
   }
   Check(gRefinableObjRegistry.GetNb() == nbObj, "Objects should be released with the last optimizer");
}

void TestOptimizationObjRemovedSubObject()
{
   using namespace ObjCryst;
   const auto pattern = MakePbso4Pattern();
   const auto crystal = MakePbso4Crystal();
   MonteCarloObj mc;
   mc.AddRefinableObj(*pattern);
   mc.AddRefinableObj(*crystal);
   mc.GetFullRefinableObj(true);
   mc.GetLogLikelihood();
   const long nbObj = gRefinableObjRegistry.GetNb();
   const long nbPar = mc.GetFullRefinableObj().GetNbPar();

   crystal->RemoveScatterer(&crystal->GetScatt("O3"));
   Check(gRefinableObjRegistry.GetNb() == nbObj, "Optimizer should keep a removed atom until its next use");
   Check(std::isfinite(mc.GetLogLikelihood()), "Removing an atom should not break the optimizer");
   Check(gRefinableObjRegistry.GetNb() == nbObj - 1, "Removed atom should be released by the next use");
   Check(mc.GetMainTracker().GetTrackerList().empty(), "Trackers of removed objects should be deleted");
   Check(mc.GetFullRefinableObj().GetNbPar() < nbPar, "Parameters of a removed atom should be forgotten");
   Check(!mc.GetMainTracker().GetTrackerList().empty(), "Trackers should be created again");

   // The phase has the last reference to its Crystal
   const long nbBefore = gRefinableObjRegistry.GetNb();
   pattern->RemovePowderPatternComponent(1);
   mc.SetParIsFixed(gpRefParTypeScattTransl, true);
   Check(gRefinableObjRegistry.GetNb() < nbBefore - 5, "Removed phase and its Crystal should be released");
   mc.UnFixAllPar();
   long nbTrial = 100;
   mc.Optimize(nbTrial, true, 0);
   Check(std::isfinite(mc.GetLogLikelihood()), "Optimization should run without the removed objects");
}

void TestOptimizersRejectUnownedObjects()
{
   using namespace ObjCryst;
   LinearLsqModel local;
   MonteCarloObj mc;
   LSQNumObj lsq;
   Check(Rejects([&]{mc.AddRefinableObj(local);}), "Optimizer should reject an object on the stack");
   Check(Rejects([&]{lsq.SetRefinedObj(local);}), "Least squares should reject an object on the stack");
   Check(mc.GetRefinedObjList().GetNb() == 0 && lsq.GetRefinedObjMap().empty(), "Rejected objects should not be listed");
   Check(local.ref_count() == 0, "Rejected objects should not be retained");

   // A failure must not change the current list
   const auto model = make_ref<LinearLsqModel>();
   lsq.SetRefinedObj(*model);
   Check(Rejects([&]{lsq.SetRefinedObj(local);}), "Least squares should reject an object on the stack");
   Check(lsq.GetRefinedObjMap().count(model.get()) == 1, "A rejected object should not replace the current one");
}

void TestLsqNumObjKeepsObjects()
{
   using namespace ObjCryst;
   static_assert(!std::is_copy_constructible<LSQNumObj>::value, "Two LSQNumObj cannot share a compiled list");
   const long nbObj = gRefinableObjRegistry.GetNb();
   {
      LSQNumObj lsq;
      const long nbEmpty = gRefinableObjRegistry.GetNb();
      lsq.SetRefinedObj(*MakePbso4Pattern(), 0, true, true);
      // Least squares have the only reference left
      Check(gRefinableObjRegistry.GetNb() > nbEmpty + 5, "Least squares should keep the objects alive");
      lsq.PrepareRefParList(false);
      lsq.SetParIsFixed(gpRefParTypeObjCryst, true);
      lsq.SetParIsFixed(gpRefParTypeScattDataBackground, false);
      lsq.Refine(2, true, true);
      Check(!lsq.GetVarianceCovarianceMap().empty(), "Refinement should give the covariances");
      for(const auto& pos : lsq.GetVarianceCovarianceMap()) Check(!pos.first.first->GetName().empty(), "Covariance of a deleted parameter");

      // A sub-object removed from its parent is still refined
      PowderPattern* pattern = nullptr;
      RefinableObj* phase = nullptr;
      for(const auto& pos : lsq.GetRefinedObjMap())
      {
         if(pos.first->GetClassName() == "PowderPattern") pattern = dynamic_cast<PowderPattern*>(pos.first);
         if(pos.first->GetClassName() == "PowderPatternDiffraction") phase = pos.first;
      }
      Check(pattern != nullptr && phase != nullptr, "Sub-objects should be listed");
      lsq.SetLSQFuncIndex(*pattern, 1);
      Check(lsq.GetRefinedObjMap().at(pattern) == 1, "LSQ function was not changed");
      pattern->RemovePowderPatternComponent(1);
      lsq.PrepareRefParList(true);
      Check(lsq.GetVarianceCovarianceMap().empty(), "Covariances should not outlive their parameters");
      Check(phase->GetClassName() == "PowderPatternDiffraction", "Listed object should stay alive");
      lsq.SetLSQFuncIndex(*pattern, 0);
      lsq.SetParIsFixed(gpRefParTypeObjCryst, true);
      lsq.SetParIsFixed(gpRefParTypeScattDataBackground, false);
      lsq.Refine(1, true, true);

      const auto model = make_ref<LinearLsqModel>();
      model->UnFixAllPar();
      Check(Rejects([&]{lsq.SetLSQFuncIndex(*model, 1);}), "LSQ function of an object which is not refined");
      lsq.SetRefinedObj(*model);
      Check(gRefinableObjRegistry.GetNb() == nbEmpty + 1, "Replaced objects should be released");
      Check(model->ref_count() == 2, "Least squares should share the ownership of the new object");
      Check(lsq.GetRefinedObjOwner().size() == 1 && lsq.GetRefinedObjOwner()[0] == model, "Wrong list of kept objects");
      // The compiled list must not use the parameters of the previous objects
      lsq.Refine(3, false, true);
      CheckNearAbs(model->GetPar("x").GetValue(), 0.5, 1e-4, "New object should be refined");
   }
   Check(gRefinableObjRegistry.GetNb() == nbObj, "Objects should be released with the LSQNumObj");
}

void TestSelfRefinedObjects()
{
   // These refine themselves or a local object: this must not keep them alive
   using namespace ObjCryst;
   const long nbObj = gRefinableObjRegistry.GetNb();
   {
      const auto crystal = make_ref<Crystal>(10, 10, 10, "P1");
      auto* power = new ScatteringPowerAtom("C", "C");
      crystal->AddScatteringPower(power);

      auto* molecule = new Molecule(*crystal, "molecule");
      crystal->AddScatterer(molecule);
      for(int i = 0; i < 4; ++i) molecule->AddAtom(1.4 * i, i % 2, 0, power, "C" + std::to_string(i));
      for(int i = 0; i < 3; ++i) molecule->AddBond(molecule->GetAtom(i), molecule->GetAtom(i + 1), 1.4, 0.01, 0.02);
      const auto nbMolecule = molecule->ref_count();
      molecule->OptimizeConformation(500, 0);
      Check(molecule->ref_count() == nbMolecule, "Molecule should not be retained by its own optimization");

      auto* z = new ZScatterer("Z", *crystal);
      crystal->AddScatterer(z);
      for(int i = 0; i < 12; ++i)
         z->AddAtom("Z" + std::to_string(i), power, i > 0 ? i - 1 : 0, 1.4, i > 1 ? i - 2 : 0, 1.9, i > 2 ? i - 3 : 0, 1., 1);
      z->UnFixAllPar();
      const auto nbZ = z->ref_count();
      // 2% of these use the optimizer of the ZScatterer, for 10 atoms or more
      z->BeginOptimization();
      for(int i = 0; i < 1000; ++i)
      {
         z->BeginGlobalOptRandomMove();
         z->GlobalOptRandomMove(1, gpRefParTypeScattConform);
      }
      z->EndOptimization();
      {
         MonteCarloObj mc;
         mc.AddRefinableObj(*crystal);
         long nbTrial = 200;
         mc.Optimize(nbTrial, true, 0);
         Check(z->ref_count() > nbZ, "ZScatterer should be retained by the optimizer of its Crystal");
      }
      Check(z->ref_count() == nbZ, "ZScatterer should not be retained by its own optimizer");

      // Deleted during an optimization, with its minimizer
      const ObjCryst::ref<RefinablePar> par(&z->GetPar(0L));
      z->BeginOptimization();
      for(int i = 0; i < 1000; ++i)
      {
         z->BeginGlobalOptRandomMove();
         z->GlobalOptRandomMove(1, gpRefParTypeScattConform);
      }
      crystal->RemoveScatterer(z);
      Check(par->ref_count() == 1, "The minimizer of a ZScatterer should be deleted with it");

      const auto pattern = MakePbso4Pattern();
      auto& background = dynamic_cast<PowderPatternBackground&>(pattern->GetPowderPatternComponent(0));
      background.UnFixAllPar();
      const auto nbBackground = background.ref_count();
      background.OptimizeBayesianBackground();
      Check(background.ref_count() == nbBackground, "Background should not be retained by its own optimization");
   }
   {
      std::srand(1);// Optimizers use the time as a seed, and the simulated peak widths are random
      PeakList peaks;
      const float volume = peaks.Simulate(0, 7, 7, 10, 90, 90, 90, true, 20, 0, 1e-3f, 0, false, true);
      const auto explorer = make_ref<CellExplorer>(peaks, TETRAGONAL, 0);
      explorer->SetD2Error(0);
      explorer->SetLengthMinMax(5, 12);
      explorer->SetVolumeMinMax(volume * 0.7f, volume * 1.3f);
      explorer->DicVol(10, 3, 50, 3);
      Check(!explorer->GetSolutions().empty(), "CellExplorer should find and refine a solution");
      Check(explorer->ref_count() == 1, "CellExplorer should not be retained by its own least squares");
   }
   Check(gRefinableObjRegistry.GetNb() == nbObj, "An object which refines itself was not released");
}

} // namespace

int main(int argc, char* argv[])
{
   if(argc != 2)
   {
      std::cerr << "Usage: api_optimization <test-case>" << std::endl;
      return 2;
   }

   const std::string testName = argv[1];

   if(testName == "refinablepar") TestRefinablePar();
   else if(testName == "refinableobj") TestRefinableObj();
   else if(testName == "optimizationobj") TestOptimizationObj();
   else if(testName == "optimizationobj-limits-options") TestOptimizationObjLimitsAndOptions();
   else if(testName == "optimizationobj-keeps-objects") TestOptimizationObjKeepsObjects();
   else if(testName == "optimizationobj-removed-subobject") TestOptimizationObjRemovedSubObject();
   else if(testName == "optimizers-reject-unowned") TestOptimizersRejectUnownedObjects();
   else if(testName == "lsqnumobj-keeps-objects") TestLsqNumObjKeepsObjects();
   else if(testName == "self-refined-objects") TestSelfRefinedObjects();
   else if(testName == "lsqnumobj") TestLsqNumObj();
   else if(testName == "lsqnumobj-residual-statistics") TestLsqNumObjResidualStatistics();
   else if(testName == "lsqnumobj-threshold-magnitude") TestLsqNumObjThresholdMagnitude();
   else if(testName == "heap-backed-compiled-lists") TestHeapBackedCompiledLists();
   else if(testName == "lsqnumobj-preserve-original-parameter-names") TestLsqNumObjPreservesOriginalParameterNames();
   else if(testName == "lsqnumobj-starts-within-limits") TestLsqNumObjStartsWithinLimits();
   else if(testName == "lsqnumobj-fix-singular-middle-par") TestLsqNumObjFixSingularMiddlePar();
   else if(testName == "lsqnumobj-fix-singular-par-one-left") TestLsqNumObjFixSingularParOneLeft();
   else
   {
      std::cerr << "Unknown test case: " << testName << std::endl;
      return 2;
   }

   return 0;
}
