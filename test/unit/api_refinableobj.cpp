// Unit tests for RefinablePar/RefinableObj proxy behavior.
#include <cmath>
#include <iostream>
#include <new>
#include <string>
#include <vector>

#include "ObjCryst/RefinableObj/RefinableObj.h"

#include "test_common.h"

using namespace objcryst_test;

namespace
{

class TestRefObj: public ObjCryst::RefinableObj
{
   public:
      TestRefObj(const std::string &className, const std::string &name)
         : mClassName(className)
      {
         this->SetName(name);
      }
      const std::string& GetClassName() const {return mClassName;}
   private:
      std::string mClassName;
};

void TestProxyWithOneParentPrefix()
{
   using namespace ObjCryst;
   REAL x=0.1;
   TestRefObj source("ChildClass","child");
   source.AddPar(new RefinablePar("x",&x,-1.,1.,gpRefParTypeObjCryst));

   TestRefObj parent("ParentClass","parent");
   source.RegisterClient(parent);

   RefinableObj holder;
   holder.AddPar(source,false);

   Check(holder.GetNbPar()==1,"Proxy parameter should be added");
   Check(source.GetPar(0L).GetName()=="x","Original parameter name should stay unchanged");
   Check(source.GetParNameHierarchy(source.GetPar(0L),0)=="x",
         "Hierarchy helper with zero parent should return plain parameter name");
   Check(source.GetParNameHierarchy(source.GetPar(0L),1)=="ParentClass:parent:x",
         "Hierarchy helper should build one-parent prefix");
   Check(holder.GetPar(0L).GetName()=="ParentClass:parent:x",
         "Proxy parameter should use one-parent prefix");
}

void TestProxyWithTwoParentPrefix()
{
   using namespace ObjCryst;
   REAL y=0.2;
   TestRefObj source("ChildClass","child");
   source.AddPar(new RefinablePar("y",&y,-1.,1.,gpRefParTypeObjCryst));

   TestRefObj parent("ParentClass","parent");
   TestRefObj grandParent("GrandParentClass","grand");
   source.RegisterClient(parent);
   parent.RegisterClient(grandParent);

   Check(source.GetParNameHierarchy(source.GetPar(0L),2)=="GrandParentClass:grand:ParentClass:parent:y",
         "Hierarchy helper should build two-parent prefix");

   RefinableObj holder;
   holder.AddPar(source,false);

   Check(holder.GetNbPar()==1,"Proxy parameter should be added");
   Check(holder.GetPar(0L).GetName()=="GrandParentClass:grand:ParentClass:parent:y",
         "Proxy parameter should use two-parent prefix");
}

void TestProxyDelegatesToOriginal()
{
   using namespace ObjCryst;
   REAL v=0.25;
   TestRefObj source("SourceClass","source");
   source.AddPar(new RefinablePar("v",&v,-1.,1.,gpRefParTypeObjCryst));

   RefinableObj holder;
   holder.AddPar(source,false);
   RefinablePar &proxy=holder.GetPar(0L);
   RefinablePar &original=source.GetPar(0L);

   proxy.SetMin(-0.3);
   proxy.SetMax(0.4);
   CheckNearAbs(original.GetMin(), -0.3, 1e-12, "Proxy minimum should update original");
   CheckNearAbs(original.GetMax(), 0.4, 1e-12, "Proxy maximum should update original");

   original.SetIsUsed(false);
   Check(!proxy.IsUsed(), "Original used flag should be visible through proxy");

   proxy.SetValue(0.35);
   CheckNearAbs(original.GetValue(), 0.35, 1e-12, "Proxy value update should mutate original");
   CheckNearAbs(v, 0.35, 1e-12, "Proxy value update should mutate underlying scalar");

   const RefParType delegatedType(gpRefParTypeObjCryst,"DelegatedType");
   proxy.SetType(&delegatedType);
   Check(original.GetType()==&delegatedType, "Proxy type update should propagate to original");
}

void TestProxyDeepHierarchy()
{
   // Verifies that GetParNameHierarchy follows the ancestry chain recursively
   // through three levels of the client registry.
   using namespace ObjCryst;
   REAL z=0.3;
   TestRefObj source("ChildClass","child");
   source.AddPar(new RefinablePar("z",&z,-1.,1.,gpRefParTypeObjCryst));

   TestRefObj parent("ParentClass","parent");
   TestRefObj grandParent("GrandParentClass","grand");
   TestRefObj greatGrandParent("GreatGrandParentClass","great");
   source.RegisterClient(parent);
   parent.RegisterClient(grandParent);
   grandParent.RegisterClient(greatGrandParent);

   Check(source.GetParNameHierarchy(source.GetPar(0L),0)=="z",
         "Depth 0: plain name");
   Check(source.GetParNameHierarchy(source.GetPar(0L),1)=="ParentClass:parent:z",
         "Depth 1: one prefix");
   Check(source.GetParNameHierarchy(source.GetPar(0L),2)=="GrandParentClass:grand:ParentClass:parent:z",
         "Depth 2: two prefixes");
   Check(source.GetParNameHierarchy(source.GetPar(0L),3)=="GreatGrandParentClass:great:GrandParentClass:grand:ParentClass:parent:z",
         "Depth 3: three prefixes (recursive traversal)");
}

void TestProxyCollisionFallback()
{
   // When two source objects produce the same hierarchy name for a parameter,
   // the second proxy should get an address suffix and a warning is printed.
   using namespace ObjCryst;
   REAL x1=0.1, x2=0.2;
   TestRefObj source1("ChildClass","child");
   source1.AddPar(new RefinablePar("x",&x1,-1.,1.,gpRefParTypeObjCryst));

   TestRefObj source2("ChildClass","child");
   source2.AddPar(new RefinablePar("x",&x2,-1.,1.,gpRefParTypeObjCryst));

   TestRefObj parent("ParentClass","parent");
   source1.RegisterClient(parent);
   source2.RegisterClient(parent);

   RefinableObj holder;
   holder.AddPar(source1, false);
   // source2 generates the same hierarchy name "ParentClass:parent:x" -> collision
   holder.AddPar(source2, false);

   Check(holder.GetNbPar()==2, "Both proxy parameters should be added");
   Check(holder.GetPar(0L).GetName()=="ParentClass:parent:x",
         "First proxy should have plain hierarchy name");
   const std::string name2=holder.GetPar(1L).GetName();
   const std::string prefix="ParentClass:parent:x:";
   Check(name2.size()>prefix.size() && name2.substr(0,prefix.size())==prefix,
         "Second proxy should have address suffix appended after hierarchy name");
}

// A real storage owner: copies and proxies can outlive both list membership
// and the model, but must never read expired backing storage or clocks.
class ParameterOwner : public ObjCryst::RefinableObj
{
   public:
      /// Use the second value for the parameter
      void ChangeValueAddress()
      {
         this->GetPar(0L).Init("changed",&mValue2,-10.,10.,ObjCryst::gpRefParTypeObjCryst);
      }
      ParameterOwner()
      {
         using namespace ObjCryst;
         RefinablePar p("borrowed",&mValue,-10.,10.,gpRefParTypeObjCryst);
         p.AssignClock(mValueClock);
         AddPar(p);
      }
   private:
      REAL mValue=1.5,mValue2=2.5;
      ObjCryst::RefinableObjClock mValueClock;
};

void TestBorrowedParameterLifetime()
{
   using namespace ObjCryst;
   ObjCryst::ref<RefinablePar> original, copy, proxy;
   {
      auto source=make_ref<ParameterOwner>();
      original=&source->GetPar(0L);
      RefinableObj copied, delegated;
      copied.AddPar(*source,true);
      delegated.AddPar(*source,false);
      copy=&copied.GetPar(0L);
      proxy=&delegated.GetPar(0L);
      Check(original->ref_count()==3,"Source membership, caller and proxy must share descriptor count");
      copy->SetValue(2.5);
      CheckNearAbs(proxy->GetValue(),2.5,1e-6,"Copies/proxies must share backing values");
      copy->SetIsFixed(true);
      Check(!original->IsFixed(),"Copied metadata remains independent");
      proxy->SetMin(-8.);
      CheckNearAbs(original->GetMin(),-8.,1e-6,"Proxy metadata must delegate");
      // A copy made from a proxy must use the current source metadata, not
      // stale attributes from when the proxy was originally created.
      RefinableObj copyOfProxy;
      copyOfProxy.AddPar(delegated,true);
      CheckNearAbs(copyOfProxy.GetPar(0L).GetMin(),-8.,1e-6,"Copying proxy must copy current source attributes");
      source->RemovePar(original.get());
      copied.ResetParList();
      delegated.ResetParList();
      Check(original->ref_count()==2,"Removal releases membership without breaking proxy reference");
      CheckNearAbs(original->GetValue(),2.5,1e-6,"Removing a list entry must not invalidate live storage");
      CheckNearAbs(copy->GetValue(),2.5,1e-6,"Removing alias must not invalidate original");
   }
   for(const auto& par:{original,copy,proxy})
   {
      Check(par->GetPointer()==nullptr,"All aliases must observe value invalidation after owner dies");
      Check(!par->GetName().empty(),"Detached descriptor metadata remains available");
      par->SetMin(-2.); // Dead clock notification must be safely ignored.
      CheckNearAbs(par->GetMin(),-2.,1e-6,"Detached metadata can still be edited");
      int rejected=0;
      try{par->GetValue();}catch(const ObjCrystException&){++rejected;}
      try{par->SetValue(3.);}catch(const ObjCrystException&){++rejected;}
      try{par->GetHumanValue();}catch(const ObjCrystException&){++rejected;}
      try{par->SetHumanValue(3.);}catch(const ObjCrystException&){++rejected;}
      try{par->Mutate(0.);}catch(const ObjCrystException&){++rejected;}
      try{par->MutateTo(3.);}catch(const ObjCrystException&){++rejected;}
      try{par->GetDerivStep();}catch(const ObjCrystException&){++rejected;}
      try{par->SetLimitsRelative(-1.,1.);}catch(const ObjCrystException&){++rejected;}
      Check(rejected==8,"Value-dependent operations on expired backing storage must reject safely");
   }
}

void TestParameterInitAfterAddPar()
{
   using namespace ObjCryst;
   auto source=make_ref<ParameterOwner>();
   ObjCryst::ref<RefinablePar> par(&source->GetPar(0L)), copy=make_ref<RefinablePar>(*par);
   source->ChangeValueAddress();
   CheckNearAbs(par->GetValue(),2.5,1e-6,"The parameter uses its new value");
   CheckNearAbs(copy->GetValue(),1.5,1e-6,"The previous copy still uses the first value");
   RefinableObj other;
   other.AddPar(par.get());
   source.reset();
   Check(!par->GetPointer() && !copy->GetPointer(),"Both values expire with their object, not with the last list");
}

void TestIndependentlyOwnedParameter()
{
   using namespace ObjCryst;
   auto original=make_ref<RefinablePar>();
   original->InitOwnedValue("owned",2.,-10.,10.,gpRefParTypeObjCryst);
   ObjCryst::ref<RefinablePar> copy, proxy;
   {
      RefinableObj first, second, aliases, copied;
      first.AddPar(original.get());
      second.AddPar(original.get());
      Check(original->ref_count()==3,"Each list must own one reference to same descriptor");
      first.RemovePar(original.get());
      Check(original->ref_count()==2,"Removing one list membership releases only its own reference");
      aliases.AddPar(second,false);
      copied.AddPar(second,true);
      proxy=&aliases.GetPar(0L);
      copy=&copied.GetPar(0L);
      RefinableObjClock localClock;
      original->AssignClock(localClock);
      copy->AssignClock(localClock);
      proxy->AssignClock(localClock);
      // Its independent value is still alive after this clock is destroyed.
   }
   original.reset();
   proxy->SetValue(3.5);
   CheckNearAbs(copy->GetValue(),3.5,1e-6,"Independently owned scalar survives all containing lists");
   proxy.reset();
   copy->SetValue(4.5);
   CheckNearAbs(copy->GetValue(),4.5,1e-6,"Copy retains independent backing after original descriptor dies");
}

class LinearLSQObj: public ObjCryst::RefinableObj
{
   public:
      LinearLSQObj(): mCalc(1)
      {
         this->AddPar(new ObjCryst::RefinablePar("x",&mX,0.,1.,ObjCryst::gpRefParTypeObjCryst,
                                                 ObjCryst::REFPAR_DERIV_STEP_ABSOLUTE));
      }
      const std::string& GetClassName() const
      {
         static const std::string className="LinearLSQObj";
         return className;
      }
      unsigned int GetNbLSQFunction() const {return 1;}
      const CrystVector_REAL& GetLSQCalc(const unsigned int) const
      {
         mCalc(0)=3*mX;
         return mCalc;
      }
   private:
      REAL mX=0.;
      mutable CrystVector_REAL mCalc;
};

void TestLSQDerivAtLimit()
{
   // The numerical derivative must stay correct when the -step probe is
   // clamped to the parameter's lower limit, and the value must be restored.
   using namespace ObjCryst;
   LinearLSQObj obj;
   RefinablePar &x=obj.GetPar("x");
   x.SetIsFixed(false);
   x.SetIsLimited(true);
   // The calc is linear, so any step gives the exact derivative; a large one
   // keeps the rounding error small also with REAL=float.
   x.SetDerivStep(1e-2);

   x.SetValue(0.);
   CheckNearAbs(obj.GetLSQDeriv(0,x)(0), 3., 1e-4, "Derivative at the lower limit");
   CheckNearAbs(x.GetValue(), 0., 0., "Value restored at the lower limit");

   x.SetValue(0.5);
   CheckNearAbs(obj.GetLSQDeriv(0,x)(0), 3., 1e-4, "Derivative inside the limits");
   CheckNearAbs(x.GetValue(), 0.5, 0., "Value restored inside the limits");

   // Outside the limits only a warning is printed. Both probes clamp to the
   // lower limit, so the derivative is 0, and the value ends at the limit.
   // SetValue clamps to the limits, so set the value while they are disabled.
   x.SetIsLimited(false);
   x.SetValue(-0.1);
   x.SetIsLimited(true);
   CheckNearAbs(obj.GetLSQDeriv(0,x)(0), 0., 0., "Derivative outside the limits");
   CheckNearAbs(x.GetValue(), 0., 0., "Value clamped to the lower limit");
}

class ConstantRestraint: public ObjCryst::Restraint
{
   public:
      REAL GetLogLikelihood() const override { return 2; }
};

void TestRestraintLifetime()
{
   using namespace ObjCryst;
   auto restraint=make_ref<ConstantRestraint>();
   auto* borrowed=restraint.get();
   RefinableObj obj;
   obj.AddRestraint(borrowed);
   restraint.reset();
   Check(borrowed->ref_count()==1,"A restraint should be kept alive by its object");
   CheckNearAbs(obj.GetLogLikelihood(),2,1e-6,"Likelihood of the restraint");
   restraint=borrowed;
   obj.RemoveRestraint(borrowed);
   Check(restraint->ref_count()==1,"A removed restraint should be released");
   CheckNearAbs(obj.GetLogLikelihood(),0,1e-6,"Likelihood without restraint");

   ConstantRestraint local;
   bool rejected=false;
   try { obj.AddRestraint(&local); } catch(const ObjCrystException&) { rejected=true; }
   Check(rejected,"A restraint without owner should be rejected");
}

void TestRandomMoveWithoutBegin()
{
   using namespace ObjCryst;
   // Memory which is not zero, to detect a member which is not initialised
   alignas(RefinableObj) static unsigned char memory[sizeof(RefinableObj)];
   for(volatile unsigned char &c : memory) c=1;
   RefinableObj *obj=new(memory) RefinableObj;
   REAL x=0.5;
   {
      auto par=make_ref<RefinablePar>("x",&x,0.,1.,gpRefParTypeObjCryst,REFPAR_DERIV_STEP_ABSOLUTE,true,false);
      par->SetGlobalOptimStep(.1);
      obj->AddPar(par.get());
   }
   obj->PrepareForRefinement();
   obj->GlobalOptRandomMove(1);
   Check(x!=0.5,"The first random move should change the parameter");
   const REAL moved=x;
   obj->GlobalOptRandomMove(1);
   Check(x==moved,"There should be only one move until the next BeginGlobalOptRandomMove()");
   obj->~RefinableObj();
}

void TestFindProxyByPointer()
{
   using namespace ObjCryst;
   REAL x=0.1, y=0.2;
   auto source=make_ref<RefinablePar>("x",&x,-1.,1.,gpRefParTypeObjCryst);
   auto proxy=make_ref<RefinableParProxy>(*source,"proxy");
   source->Init("y",&y,-1.,1.,gpRefParTypeObjCryst);
   struct Holder: RefinableObj { using RefinableObj::FindPar; } holder;
   holder.AddPar(proxy.get());
   Check(proxy->GetPointer()==&y,"A proxy should follow its source");
   Check(holder.FindPar(&y)==0,"A proxy should be found with the current pointer of its source");
   Check(holder.FindPar(&x)==-1,"A proxy should not be found with a previous pointer of its source");
   Check(holder.FindPar((const REAL*)nullptr)==-1,"A null pointer should not be found");
   holder.GetPar(&y).SetValue(0.3);
   CheckNearAbs(y,0.3,1e-6,"Value changed through the proxy");
}

} // namespace

int main(int argc, char* argv[])
{
   if(argc != 2)
   {
      std::cerr << "Usage: api_refinableobj <test-case>" << std::endl;
      return 2;
   }

   const std::string testName = argv[1];

   if(testName == "proxy-one-parent-prefix") TestProxyWithOneParentPrefix();
   else if(testName == "proxy-two-parent-prefix") TestProxyWithTwoParentPrefix();
   else if(testName == "proxy-delegation") TestProxyDelegatesToOriginal();
   else if(testName == "proxy-deep-hierarchy") TestProxyDeepHierarchy();
   else if(testName == "proxy-collision-fallback") TestProxyCollisionFallback();
   else if(testName == "borrowed-parameter-lifetime") TestBorrowedParameterLifetime();
   else if(testName == "parameter-init-after-addpar") TestParameterInitAfterAddPar();
   else if(testName == "owned-parameter-lifetime") TestIndependentlyOwnedParameter();
   else if(testName == "lsq-deriv-at-limit") TestLSQDerivAtLimit();
   else if(testName == "restraint-lifetime") TestRestraintLifetime();
   else if(testName == "random-move-without-begin") TestRandomMoveWithoutBegin();
   else if(testName == "find-proxy-by-pointer") TestFindProxyByPointer();
   else
   {
      std::cerr << "Unknown test case: " << testName << std::endl;
      return 2;
   }

   return 0;
}
