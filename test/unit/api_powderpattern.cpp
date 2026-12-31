// Extended unit tests for PowderPattern, PowderPatternBackground,
// PowderPatternDiffraction, the ReflectionProfile* classes and the
// ScatteringCorr subclasses.
#include <algorithm>
#include <cmath>
#include <iostream>
#include <map>
#include <sstream>
#include <string>
#include <tuple>
#include <vector>

#include "ObjCryst/ObjCryst/Crystal.h"
#include "ObjCryst/ObjCryst/DiffractionDataSingleCrystal.h"
#include "ObjCryst/ObjCryst/PowderPattern.h"
#include "ObjCryst/ObjCryst/ReflectionProfile.h"
#include "ObjCryst/ObjCryst/ScatteringCorr.h"

#include "test_common.h"

using namespace objcryst_test;

namespace
{

constexpr REAL kPowderGroundTruthAbsTol = 1e-2f;
// Regression fixtures are generated in single precision by default, while
// libobjcryst/pyobjcryst uses double precision; keep relTol loose enough so
// the same ground-truth checks remain stable in both build modes.
constexpr REAL kPowderGroundTruthRelTol = 5e-4f;

void TestPowderPatternBackground()
{
   using namespace ObjCryst;
   PowderPattern p;
   p.SetRadiationType(RAD_XRAY);
   p.SetWavelength("CuA1");
   p.SetPowderPatternPar(0, 0.01 * DEG2RAD, 800);
   CrystVector_REAL obs(800);
   obs = 10;
   p.SetPowderPatternObs(obs);

   auto* bg = new PowderPatternBackground;
   CrystVector_REAL x(2), y(2);
   x(0) = 0;
   x(1) = 8.0 * DEG2RAD;
   y(0) = 5;
   y(1) = 7;
   bg->SetInterpPoints(x, y);
   p.AddPowderPatternComponent(*bg);
   p.Prepare();

   Check(p.GetNbPowderPatternComponent() == 1, "PowderPattern background component not added");
   Check(p.GetPowderPatternCalc().numElements() == p.GetNbPoint(), "PowderPattern calc size mismatch");
}

void TestBackgroundParameterLifetime()
{
   using namespace ObjCryst;
   auto bg=make_ref<PowderPatternBackground>();
   CrystVector_REAL x(2), y(2);
   x(0)=0.; x(1)=.1; y=10.;
   bg->SetInterpPoints(x,y);
   ObjCryst::ref<RefinablePar> old(&bg->GetPar(0L));
   RefinableObj proxies;
   proxies.AddPar(*bg,false);
   ObjCryst::ref<RefinablePar> proxy(&proxies.GetPar(0L));
   // Rebuilding at the same size changes logical interpolation point identity.
   y=20.; bg->SetInterpPoints(x,y);
   Check(old->GetPointer()==nullptr && proxy->GetPointer()==nullptr,
         "Previous interpolation parameters and their aliases must invalidate on rebuild");
   ObjCryst::ref<RefinablePar> resized(&bg->GetPar(0L));
   x.resize(3); y.resize(3); x(0)=0.; x(1)=.1; x(2)=.2; y=30.;
   bg->SetInterpPoints(x,y);
   Check(resized->GetPointer()==nullptr,"Resizing interpolation data must invalidate old backing values");
   ObjCryst::ref<RefinablePar> retained(&bg->GetPar(0L));
   CheckNearAbs(retained->GetValue(),30.,1e-6,"New interpolation parameter must use current backing storage");
   bg.reset();
   Check(retained->GetPointer()==nullptr,"Owner destruction must invalidate remaining parameter values");
   bool rejected=false;
   try{retained->SetValue(31.);}catch(const ObjCrystException&){rejected=true;}
   Check(rejected,"Expired interpolation parameter mutation must be rejected");
}

void TestPowderPatternBackgroundHist()
{
   using namespace ObjCryst;
   PowderPattern p;
   p.SetPowderPatternPar(0, 0.01 * DEG2RAD, 5);
   CrystVector_REAL obs(5);
   obs = 0;
   p.SetPowderPatternObs(obs);

   auto* bg = new PowderPatternBackgroundHist;
   CrystVector_REAL hist(5);
   for(long i=0;i<hist.numElements();++i) hist(i)=i+1;
   bg->SetHistogram(hist);
   p.AddPowderPatternComponent(*bg);

   Check(p.GetNbPowderPatternComponent() == 1,
         "Histogram background component not added");
   Check(!bg->IsScalable(),
         "Histogram background should use its own Scale parameter");
   Check(bg->GetNbPar() == 1 && bg->GetPar(0L).GetName() == "Scale",
         "Histogram background should have one Scale parameter");

   const CrystVector_REAL stored = bg->GetHistogram();
   for(long i=0;i<hist.numElements();++i)
      CheckNearAbs(stored(i),hist(i),1e-12,
                   "Histogram background data mismatch");

   bg->GetPar("Scale").SetValue(2.5);
   const CrystVector_REAL componentCalc = bg->GetPowderPatternCalc();
   const CrystVector_REAL patternCalc = p.GetPowderPatternCalc();
   for(long i=0;i<hist.numElements();++i)
   {
      const REAL expected=2.5*hist(i);
      CheckNearAbs(componentCalc(i),expected,1e-12,
                   "Histogram component scaling mismatch");
      CheckNearAbs(patternCalc(i),expected,1e-12,
                   "Histogram contribution to powder pattern mismatch");
   }

   hist=3;
   bg->SetHistogram(hist);
   const CrystVector_REAL updatedCalc = bg->GetPowderPatternCalc();
   for(long i=0;i<hist.numElements();++i)
      CheckNearAbs(updatedCalc(i),7.5,1e-12,
                   "Updated histogram did not invalidate calculation");

   CrystVector_REAL wrongSize(4);
   wrongSize=1;
   bg->SetHistogram(wrongSize);
   bool mismatchThrown=false;
   try
   {
      bg->GetPowderPatternCalc();
   }
   catch(const ObjCrystException&)
   {
      mismatchThrown=true;
   }
   Check(mismatchThrown,
         "Histogram size mismatch should raise ObjCrystException");
}

void TestPowderPatternBackgroundHistXML()
{
   using namespace ObjCryst;
   PowderPatternBackgroundHist source;
   source.SetName("dense background");
   CrystVector_REAL hist(4);
   for(long i=0;i<hist.numElements();++i) hist(i)=0.25*(i+1);
   source.SetHistogram(hist);
   source.GetPar("Scale").SetValue(3.5);
   source.GetPar("Scale").SetIsFixed(false);

   std::stringstream xml;
   source.XMLOutput(xml,0);
   XMLCrystTag tag(xml);
   PowderPatternBackgroundHist restored;
   restored.XMLInput(xml,tag);

   Check(restored.GetName() == source.GetName(),
         "Histogram background XML did not restore the name");
   Check(restored.GetNbPar() == 1,
         "Histogram background XML did not restore the Scale parameter");
   CheckNearAbs(restored.GetPar("Scale").GetValue(),3.5,1e-12,
                "Histogram background XML did not restore Scale");
   Check(!restored.GetPar("Scale").IsFixed(),
         "Histogram background XML did not restore Scale refinement state");
   const CrystVector_REAL restoredHist = restored.GetHistogram();
   Check(restoredHist.numElements() == hist.numElements(),
         "Histogram background XML restored the wrong histogram size");
   for(long i=0;i<hist.numElements();++i)
      CheckNearAbs(restoredHist(i),hist(i),1e-12,
                   "Histogram background XML data mismatch");
}

void TestPowderPatternObsInitialized()
{
   using namespace ObjCryst;
   // a new pattern has no observed intensity, unit sigma and weight, not
   // uninitialized values
   PowderPattern p;
   p.SetPowderPatternPar(0, 0.01 * DEG2RAD, 100);
   for(long i = 0; i < 100; ++i)
   {
      CheckNearAbs(p.GetPowderPatternObs()(i), 0, 1e-12, "New pattern: observed intensity is not 0");
      CheckNearAbs(p.GetPowderPatternObsSigma()(i), 1, 1e-12, "New pattern: sigma is not 1");
      CheckNearAbs(p.GetPowderPatternWeight()(i), 1, 1e-12, "New pattern: weight is not 1");
   }

   // extending the pattern keeps the observations and initializes the added points
   CrystVector_REAL obs(100);
   for(long i = 0; i < 100; ++i) obs(i) = 4 + i;
   p.SetPowderPatternObs(obs);
   CrystVector_REAL x(150);
   for(long i = 0; i < 150; ++i) x(i) = 0.01 * DEG2RAD * i;
   p.SetPowderPatternX(x);
   for(long i = 0; i < 100; ++i)
   {
      CheckNearAbs(p.GetPowderPatternObs()(i), obs(i), 1e-12, "Extended pattern: observed intensity changed");
      CheckNearAbs(p.GetPowderPatternObsSigma()(i), std::sqrt(obs(i)), 1e-6, "Extended pattern: sigma changed");
   }
   for(long i = 100; i < 150; ++i)
   {
      CheckNearAbs(p.GetPowderPatternObs()(i), 0, 1e-12, "Extended pattern: added observed intensity is not 0");
      CheckNearAbs(p.GetPowderPatternObsSigma()(i), 1, 1e-12, "Extended pattern: added sigma is not 1");
      CheckNearAbs(p.GetPowderPatternWeight()(i), 1, 1e-12, "Extended pattern: added weight is not 1");
   }
}

void TestPowderPatternDiffraction()
{
   using namespace ObjCryst;
   const auto cOwner = MakePbso4Crystal();
   Crystal& c = *cOwner;

   PowderPattern p;
   p.SetRadiationType(RAD_XRAY);
   p.SetWavelength("CuA1");
   p.SetPowderPatternPar(10 * DEG2RAD, 0.02 * DEG2RAD, 4000);
   CrystVector_REAL obs(4000);
   obs = 1;
   p.SetPowderPatternObs(obs);

   auto* phase = new PowderPatternDiffraction;
   phase->SetCrystal(c);
   phase->SetReflectionProfilePar(PROFILE_PSEUDO_VOIGT, .03 * DEG2RAD * DEG2RAD, 0, 0, 0.3, 0);
   p.AddPowderPatternComponent(*phase);
   p.Prepare();

   Check(p.GetNbPowderPatternComponent() == 1, "PowderPatternDiffraction component not added");
   Check(phase->GetNbRefl() > 0, "PowderPatternDiffraction reflection list is empty");
   Check(p.GetPowderPatternCalc().max() > 0, "PowderPattern diffraction calc is empty");
}

void TestPowderPatternScaleFactorIntegrated()
{
   // A new scale factor or background must be used by the integrated pattern, even if the full
   // pattern was calculated in between
   using namespace ObjCryst;
   auto c = make_ref<Crystal>(5.64, 5.64, 5.64, "Fm-3m");
   auto* na = new ScatteringPowerAtom("Na", "Na", 0.5);
   c->AddScatteringPower(na);
   c->AddScatterer(new Atom(0, 0, 0, "Na", na));
   auto p = make_ref<PowderPattern>();
   p->SetRadiationType(RAD_XRAY);
   p->SetWavelength("CuA1");
   p->SetPowderPatternPar(10 * DEG2RAD, 0.02 * DEG2RAD, 4000);
   auto* phase = new PowderPatternDiffraction;
   phase->SetCrystal(*c);
   phase->SetReflectionProfilePar(PROFILE_PSEUDO_VOIGT, .03 * DEG2RAD * DEG2RAD, 0, 0, 0.3, 0);
   p->AddPowderPatternComponent(*phase);
   p->Prepare();
   p->SetPowderPatternObs(p->GetPowderPatternCalc());
   const REAL sum=p->GetLSQCalc(1).sum();
   Check(sum>0, "The integrated pattern is not empty");
   p->SetScaleFactor(0, 3.);
   p->GetPowderPatternCalc();
   CheckNearAbs(p->GetLSQCalc(1).sum()/sum, 3., 1e-3, "The integrated pattern uses the new scale factor");

   // Same thing for the two kinds of background, as strong as the diffraction (single precision)
   CrystVector_REAL x(2),y(2),hist(4000);
   x(0)=0;x(1)=100*DEG2RAD;
   y=1e6;hist=1e6;
   auto* points = new PowderPatternBackground;
   points->SetInterpPoints(x,y);
   p->AddPowderPatternComponent(*points);
   auto* histogram = new PowderPatternBackgroundHist;
   histogram->SetHistogram(hist);
   p->AddPowderPatternComponent(*histogram);
   const REAL sum1=p->GetLSQCalc(1).sum(), change=(sum1-3*sum)/2;
   Check(change>0, "The integrated pattern includes the backgrounds");
   y=2e6;
   points->SetInterpPoints(x,y);
   p->GetPowderPatternCalc();
   CheckNearAbs((p->GetLSQCalc(1).sum()-sum1)/change, 1., 1e-3, "The integrated pattern uses the new background points");
   hist=2e6;
   histogram->SetHistogram(hist);
   p->GetPowderPatternCalc();
   CheckNearAbs((p->GetLSQCalc(1).sum()-sum1)/change, 2., 1e-3, "The integrated pattern uses the new background histogram");
}

void TestPowderPatternScaleFactorLifetime()
{
   using namespace ObjCryst;
   const auto crystalOwner = MakePbso4Crystal();
   Crystal& crystal = *crystalOwner;
   auto pattern = make_ref<PowderPattern>();
   std::vector<PowderPatternComponent*> components;
   std::vector<ObjCryst::ref<RefinablePar>> scales;
   for(int i=0;i<24;++i)
   {
      auto* phase = new PowderPatternDiffraction;
      phase->SetName("phase_"+std::to_string(i));
      phase->SetCrystal(crystal);
      pattern->AddPowderPatternComponent(*phase);
      pattern->SetScaleFactor(i,i+1.);
      components.push_back(phase);
      scales.emplace_back(&pattern->GetPar("Scale_"+phase->GetName()));
   }
   auto* background = new PowderPatternBackground;
   pattern->AddPowderPatternComponent(*background);
   Check(pattern->GetNbPowderPatternComponent()==25,"All components must be added beyond the old slot limit");
   const CrystVector_REAL snapshot=pattern->GetScaleFactor();
   Check(snapshot.numElements()==25,"Scale snapshot must match component count");
   for(int i=0;i<24;++i)
      CheckNearAbs(scales[i]->GetValue(),i+1.,0.,"Adding components must preserve all existing scales");

   RefinableObj proxies;
   proxies.AddPar(*pattern,false);
   constexpr int middle=8;
   scales[middle]->SetIsFixed(false);
   const std::string removedName=scales[middle]->GetName();
   const REAL *nextValue=scales[middle+1]->GetPointer();
   pattern->RemovePowderPatternComponent(*components[middle]);
   Check(scales[middle]->GetPointer()==nullptr,"Removing a phase must invalidate its scale");
   Check(scales[middle]->GetName()==removedName && !scales[middle]->IsFixed(),
         "The removed scale descriptor must retain its metadata");
   bool invalidMutation=false;
   try{scales[middle]->SetValue(5.);}catch(const ObjCrystException&){invalidMutation=true;}
   Check(invalidMutation,"Removed scale must reject value mutation");
   const auto &proxy=proxies.GetPar(proxies.GetNbPar()-24+middle);
   Check(proxy.GetPointer()==nullptr,"Compiled scale aliases must invalidate on removal");
   Check(&pattern->GetPowderPatternComponent(middle)==components[middle+1],
         "Removing a phase must shift registry positions");
   Check(&pattern->GetPar(scales[middle+1]->GetName())==scales[middle+1].get()
         && scales[middle+1]->GetPointer()==nextValue,
         "Moving a phase's index must preserve its scale descriptor and address");
   CheckNearAbs(pattern->GetScaleFactor(middle),middle+2.,0.,"Moved scale must keep its value");
   CheckNearAbs(pattern->GetScaleFactor(*components[23]),24.,0.,"Last phase must retain its scale");

   pattern->RemovePowderPatternComponent(23);
   pattern->RemovePowderPatternComponent(22);
   Check(scales.back()->GetPointer()==nullptr,"Removing the final phase must invalidate its scale");
   bool invalidIndex=false;
   try{pattern->GetScaleFactor(22);}catch(const ObjCrystException&){invalidIndex=true;}
   Check(invalidIndex,"Removed scale index must be out of range");

   auto* replacement = new PowderPatternDiffraction;
   replacement->SetName("replacement");
   replacement->SetCrystal(crystal);
   pattern->AddPowderPatternComponent(*replacement);
   CheckNearAbs(pattern->GetScaleFactor(*replacement),1.,0.,"Replacement phase must receive a fresh scale");
   Check(scales[middle]->GetPointer()==nullptr && scales.back()->GetPointer()==nullptr,
         "A new scale must never reactivate a removed descriptor");
   CheckNearAbs(snapshot(23),24.,0.,"A previous scale snapshot must be independent of component edits");
   pattern.reset();
   Check(scales[middle+1]->GetPointer()==nullptr,"Pattern destruction must invalidate remaining scales");
}

void TestPowderPatternComponentOwnership()
{
   using namespace ObjCryst;
   auto background=make_ref<PowderPatternBackground>();
   CrystVector_REAL x(2), y(2);
   x(0)=0;
   x(1)=1;
   y=5;
   background->SetInterpPoints(x,y);

   {
      PowderPattern temporary;
      background->SetParentPowderPattern(temporary);
      Check(background->HasParentPowderPattern() && !background->IsInPowderPattern(),
            "Setting the parent must not add the component to the pattern");
      Check(background->ref_count()==1,"Setting the parent must not keep the component");
   }
   Check(!background->HasParentPowderPattern(),"A component must not keep its pattern");
   string message;
   try { background->GetParentPowderPattern(); } catch(const ObjCrystException &e) { message=e.message; }
   Check(message=="This PowderPatternBackground needs its PowderPattern, which was deleted or never set",
         "Using a deleted pattern must throw an exception");

   PowderPattern other;
   other.SetPowderPatternPar(0,.01,24);
   {
      PowderPattern first;
      first.SetPowderPatternPar(0,.01,12);
      first.AddPowderPatternComponent(*background);
      first.AddPowderPatternComponent(*background);
      Check(first.GetNbPowderPatternComponent()==1 && background->ref_count()==2,
            "Repeated insertion must retain a component once");
      Check(background->IsInPowderPattern(),"The component must be in the pattern");
      Check(background->GetPowderPatternCalc().size()==12,"Background must use the first pattern grid");
      bool conflict=false;
      try { other.AddPowderPatternComponent(*background); } catch(const ObjCrystException&) { conflict=true; }
      Check(conflict && other.GetNbPowderPatternComponent()==0 && background->ref_count()==2,
            "Another pattern must reject the attached component without retaining it");
      Check(&background->GetParentPowderPattern()==&first,"A rejected insertion must preserve the parent");

      first.RemovePowderPatternComponent(*background);
      Check(background->ref_count()==1,"Removal must release the owner's reference");
      Check(!background->IsInPowderPattern() && &background->GetParentPowderPattern()==&first,
            "A removed component must still know its pattern");
      first.SetPowderPatternPar(0,.01,16);
      Check(background->GetPowderPatternCalc().size()==16,"A removed component must still be usable");

      other.AddPowderPatternComponent(*background);
      Check(background->GetPowderPatternCalc().size()==24,"Reattachment must recalculate on the new grid");
   }
   Check(&background->GetParentPowderPattern()==&other,"Former host destruction must preserve the new parent");
   auto crystal=make_ref<Crystal>(5.64,5.64,5.64,"Fm-3m");
   auto phase=make_ref<PowderPatternDiffraction>();
   phase->SetName("NaCl");
   phase->SetCrystal(*crystal);
   {
      PowderPattern owner;
      owner.SetWavelength("CuA1");
      owner.SetPowderPatternPar(10*DEG2RAD,.04*DEG2RAD,1000);
      owner.AddPowderPatternComponent(*phase);
      owner.Prepare();
   }
   Check(phase->ref_count()==1,"An outside reference must survive owner destruction");
   message.clear();
   try { phase->GetPowderPatternCalc(); } catch(const ObjCrystException &e) { message=e.message; }
   Check(message=="This PowderPatternDiffraction:NaCl needs its PowderPattern, which was deleted or never set",
         "A phase cannot be calculated after its pattern was deleted, and the exception names it");
}

void TestPowderPatternComponentMove()
{
   // A phase moved to another pattern, which was not changed since, must be calculated again
   using namespace ObjCryst;
   auto crystal=make_ref<Crystal>(5.64,5.64,5.64,"Fm-3m");
   auto* na=new ScatteringPowerAtom("Na","Na",0.5);
   crystal->AddScatteringPower(na);
   crystal->AddScatterer(new Atom(0,0,0,"Na",na));
   const auto newPattern=[](const char *wavelength,const REAL min)
   {
      auto pattern=make_ref<PowderPattern>();
      pattern->SetWavelength(wavelength);
      pattern->SetPowderPatternPar(min,.02*DEG2RAD,3000);
      return pattern;
   };
   const auto newPhase=[&crystal]()
   {
      auto phase=make_ref<PowderPatternDiffraction>();
      phase->SetCrystal(*crystal);
      phase->SetReflectionProfilePar(PROFILE_PSEUDO_VOIGT,.03*DEG2RAD*DEG2RAD,0,0,.3,0);
      return phase;
   };
   const auto calc=[](PowderPattern &pattern) -> CrystVector_REAL
   {
      pattern.Prepare();
      return pattern.GetPowderPatternCalc();
   };
   auto second=newPattern("MoA1",5*DEG2RAD), expected=newPattern("MoA1",5*DEG2RAD);
   auto fresh=newPhase(), moved=newPhase();
   expected->AddPowderPatternComponent(*fresh);
   for(const bool deleted:{false,true})
   {
      auto first=newPattern("CuA1",10*DEG2RAD);
      // The second pattern is older than what is calculated with the first one
      first->AddPowderPatternComponent(*moved);
      Check(calc(*first).max()>0,"The first pattern must be calculated");
      Check(first->GetLSQObs(1).numElements()>0 && first->GetLSQObs(1).numElements()==first->GetLSQCalc(1).numElements(),
            "The integrated pattern must be calculated");
      first->RemovePowderPatternComponent(*moved);
      Check(first->GetLSQObs(1).numElements()==0 && first->GetLSQWeight(1).numElements()==0
            && first->GetLSQCalc(1).numElements()==0,"Nothing can be integrated without a phase");
      if(deleted) first.reset();
      second->AddPowderPatternComponent(*moved);
      const CrystVector_REAL c0=calc(*expected), c1=calc(*second);
      Check(c0.max()>0,"The expected pattern must be calculated");
      for(long i=0;i<c0.numElements();++i)
         CheckNearAbs(c1(i)/c0.max(),c0(i)/c0.max(),1e-5,"A moved phase must be calculated for its new pattern");
      second->RemovePowderPatternComponent(*moved);
   }
}

void TestPowderPatternComponentCopy()
{
   using namespace ObjCryst;
   const auto crystalOwner = MakePbso4Crystal();
   Crystal& crystal = *crystalOwner;
   PowderPattern source;
   source.SetWavelength("CuA1");
   source.SetPowderPatternPar(10*DEG2RAD,.04*DEG2RAD,2000);
   CrystVector_REAL x(2), y(2), obs(2000);
   x(0)=10*DEG2RAD;
   x(1)=90*DEG2RAD;
   y=5;
   obs=27;
   source.SetPowderPatternObs(obs);

   auto background=make_ref<PowderPatternBackground>();
   background->SetName("background");
   background->SetInterpPoints(x,y);
   background->GetPar(0L).SetIsFixed(true);
   source.AddPowderPatternComponent(*background);
   auto histogram=make_ref<PowderPatternBackgroundHist>();
   histogram->SetName("histogram");
   histogram->SetHistogram(obs);
   source.AddPowderPatternComponent(*histogram);
   auto phase=make_ref<PowderPatternDiffraction>();
   phase->SetName("phase");
   phase->SetCrystal(crystal);
   source.AddPowderPatternComponent(*phase);
   source.SetScaleFactor(*phase,3.);
   source.GetPar("Scale_phase").SetIsFixed(false);
   source.Prepare();
   const REAL calculated=source.GetPowderPatternCalc().max();

   PowderPattern copy(source);
   Check(copy.GetNbPowderPatternComponent()==3,"A copy must attach all built-in component kinds");
   for(int i=0;i<3;++i)
   {
      auto &component=copy.GetPowderPatternComponent(i);
      Check(&component!=&source.GetPowderPatternComponent(i)
            && &component.GetParentPowderPattern()==&copy,
            "Copied components must have their own identity and parent");
   }
   auto &clone=dynamic_cast<PowderPatternDiffraction&>(copy.GetPowderPatternComponent(2));
   Check(&clone.GetCrystal()==&crystal && &clone.GetProfile()!=&phase->GetProfile(),
         "The phase copy must preserve the crystal dependency and clone the profile");
   CheckNearAbs(copy.GetPowderPatternObs()(0),27.,0.,"Copy must preserve observed intensity");
   CheckNearAbs(copy.GetScaleFactor(clone),3.,0.,"Copy must preserve phase scale");
   Check(!copy.GetPar("Scale_phase").IsFixed(),"Copy must preserve scale parameter metadata");
   Check(copy.GetPowderPatternComponent(0).GetPar(0L).IsFixed(),"Copy must preserve background parameter metadata");
   copy.Prepare();
   CheckNearAbs(copy.GetPowderPatternCalc().max(),calculated,1e-6,
                "The copy must reproduce the source calculation");
   copy.GetPowderPatternComponent(0).GetPar(0L).SetValue(8.);
   copy.GetPowderPatternComponent(1).GetPar("Scale").SetValue(2.);
   copy.SetScaleFactor(clone,7.);
   CheckNearAbs(background->GetPar(0L).GetValue(),5.,0.,"Copied background scalar must be independent");
   CheckNearAbs(histogram->GetPar("Scale").GetValue(),1.,0.,"Copied histogram scale must be independent");
   CheckNearAbs(source.GetScaleFactor(*phase),3.,0.,"Copied phase scale must be independent");
}

void TestPowderPatternComponentXMLReload()
{
   using namespace ObjCryst;
   PowderPattern source;
   source.SetPowderPatternPar(0,.01,4);
   CrystVector_REAL x(2), y(2), obs(4);
   x(0)=0;
   x(1)=1;
   y=6;
   obs=9;
   source.SetPowderPatternObs(obs);
   auto background=make_ref<PowderPatternBackground>();
   background->SetName("duplicate");
   background->SetInterpPoints(x,y);
   source.AddPowderPatternComponent(*background);
   auto histogram=make_ref<PowderPatternBackgroundHist>();
   histogram->SetName("duplicate");
   histogram->SetHistogram(obs);
   source.AddPowderPatternComponent(*histogram);
   source.SetScaleFactor(*background,1.5);
   source.SetScaleFactor(*histogram,3.);

   std::ostringstream saved;
   source.XMLOutput(saved);
   PowderPattern restored;
   ObjCryst::ref<PowderPatternComponent> previous;
   for(int i=0;i<2;++i)
   {
      std::istringstream xml(saved.str());
      XMLCrystTag tag(xml);
      restored.XMLInput(xml,tag);
      Check(restored.GetNbPowderPatternComponent()==2,"Reload must replace existing components");
      Check(dynamic_cast<PowderPatternBackground*>(&restored.GetPowderPatternComponent(0))
            && dynamic_cast<PowderPatternBackgroundHist*>(&restored.GetPowderPatternComponent(1)),
            "Same-name XML definitions must load in pattern order");
      CheckNearAbs(restored.GetScaleFactor(0),1.5,0.,"XML must restore first component scale");
      CheckNearAbs(restored.GetScaleFactor(1),3.,0.,"XML must restore second component scale");
      if(previous)
      {
         Check(!previous->IsInPowderPattern() && previous->ref_count()==1,
               "Reload must remove and release the old component");
      }
      previous=&restored.GetPowderPatternComponent(0);
   }
   Check(&background->GetParentPowderPattern()==&source,"XML must leave other patterns' same-name components attached");
}

void TestPowderPatternFitScaleBeginOptimization()
{
   // BeginOptimization() fits the scale factors (even fixed ones) unless the
   // "Fit Scale Factors at Beginning of Optimization" option is set to "No".
   using namespace ObjCryst;
   const auto cOwner = MakePbso4Crystal();
   Crystal& c = *cOwner;

   PowderPattern p;
   p.SetRadiationType(RAD_XRAY);
   p.SetWavelength("CuA1");
   p.SetPowderPatternPar(10 * DEG2RAD, 0.02 * DEG2RAD, 4000);
   CrystVector_REAL obs(4000);
   obs = 1;
   p.SetPowderPatternObs(obs);

   auto* phase = new PowderPatternDiffraction;
   phase->SetCrystal(c);
   phase->SetReflectionProfilePar(PROFILE_PSEUDO_VOIGT, .03 * DEG2RAD * DEG2RAD, 0, 0, 0.3, 0);
   p.AddPowderPatternComponent(*phase);
   p.Prepare();

   // the observed pattern is the calculated one at twice the scale
   obs = p.GetPowderPatternCalc();
   obs *= 2;
   p.SetPowderPatternObs(obs);
   CheckNearAbs(p.GetScaleFactor(0), 1, 0, "Initial scale factor");

   RefObjOpt &opt = p.GetOption("Fit Scale Factors at Beginning of Optimization");
   Check(opt.GetChoice() == 0, "Scale factors should be fitted by default");

   opt.SetChoice(1);
   p.BeginOptimization();
   p.EndOptimization();
   CheckNearAbs(p.GetScaleFactor(0), 1, 0, "Scale factor must not be fitted with option 'No'");

   opt.SetChoice(0);
   p.BeginOptimization();
   p.EndOptimization();
   CheckNearAbs(p.GetScaleFactor(0), 2, 1e-3, "Scale factor must be fitted with option 'Yes'");
}

void TestPowderPatternFitScaleExcludedRegionsMultiPhase()
{
   // FitScaleFactorForR/Rw with two phases and several excluded regions:
   // the observed pattern is an exact linear combination of the two phases,
   // so the least-squares scale factors must be recovered exactly, whatever
   // regions are excluded. This used to fail because the normal matrix
   // skipped the excluded region indexed by the phase number instead of
   // all excluded regions.
   using namespace ObjCryst;
   const auto c1Owner = MakePbso4Crystal();
   Crystal& c1 = *c1Owner;
   const auto c2Owner = make_ref<Crystal>(5.64, 5.64, 5.64, "Fm-3m");
   Crystal& c2 = *c2Owner;
   auto* na = new ScatteringPowerAtom("Na", "Na", 1.0);
   auto* cl = new ScatteringPowerAtom("Cl", "Cl", 1.0);
   c2.AddScatteringPower(na);
   c2.AddScatteringPower(cl);
   c2.AddScatterer(new Atom(0, 0, 0, "Na1", na, 1.));
   c2.AddScatterer(new Atom(.5, .5, .5, "Cl1", cl, 1.));

   PowderPattern p;
   p.SetRadiationType(RAD_XRAY);
   p.SetWavelength("CuA1");
   p.SetPowderPatternPar(10 * DEG2RAD, 0.02 * DEG2RAD, 4000);
   CrystVector_REAL obs(4000);
   obs = 1;
   p.SetPowderPatternObs(obs);

   auto* phase1 = new PowderPatternDiffraction;
   phase1->SetCrystal(c1);
   phase1->SetReflectionProfilePar(PROFILE_PSEUDO_VOIGT, .03 * DEG2RAD * DEG2RAD, 0, 0, 0.3, 0);
   p.AddPowderPatternComponent(*phase1);
   auto* phase2 = new PowderPatternDiffraction;
   phase2->SetCrystal(c2);
   phase2->SetReflectionProfilePar(PROFILE_PSEUDO_VOIGT, .03 * DEG2RAD * DEG2RAD, 0, 0, 0.3, 0);
   p.AddPowderPatternComponent(*phase2);
   p.Prepare();

   // Observed pattern = 2 x phase1 + 3 x phase2
   p.SetScaleFactor(0, 2);
   p.SetScaleFactor(1, 3);
   obs = p.GetPowderPatternCalc();
   p.SetPowderPatternObs(obs);

   // More excluded regions than phases, each covering strong peaks
   p.AddExcludedRegion(25 * DEG2RAD, 35 * DEG2RAD);
   p.AddExcludedRegion(44 * DEG2RAD, 47 * DEG2RAD);
   p.AddExcludedRegion(55 * DEG2RAD, 58 * DEG2RAD);

   p.SetScaleFactor(0, 1);
   p.SetScaleFactor(1, 1);
   p.FitScaleFactorForRw();
   CheckNearAbsRel(p.GetScaleFactor(0), 2, 1e-6, 1e-4, "FitScaleFactorForRw scale factor, phase 1");
   CheckNearAbsRel(p.GetScaleFactor(1), 3, 1e-6, 1e-4, "FitScaleFactorForRw scale factor, phase 2");

   p.SetScaleFactor(0, 1);
   p.SetScaleFactor(1, 1);
   p.FitScaleFactorForR();
   CheckNearAbsRel(p.GetScaleFactor(0), 2, 1e-6, 1e-4, "FitScaleFactorForR scale factor, phase 1");
   CheckNearAbsRel(p.GetScaleFactor(1), 3, 1e-6, 1e-4, "FitScaleFactorForR scale factor, phase 2");
}

void TestPowderPatternDiffractionMuRAbsorption()
{
   using namespace ObjCryst;
   const auto cOwner = MakePbso4Crystal();
   Crystal& c = *cOwner;

   PowderPattern p;
   p.SetRadiationType(RAD_XRAY);
   p.SetWavelength("CuA1");
   p.SetPowderPatternPar(10 * DEG2RAD, 0.05 * DEG2RAD, 1000);
   CrystVector_REAL obs(1000);
   obs = 1;
   p.SetPowderPatternObs(obs);

   auto* phase = new PowderPatternDiffraction;
   phase->SetCrystal(c);
   phase->SetReflectionProfilePar(PROFILE_PSEUDO_VOIGT, .03 * DEG2RAD * DEG2RAD, 0, 0, 0.3, 0);
   p.AddPowderPatternComponent(*phase);
   Check(p.GetMuR() == 0, "Default cylinder-absorption muR should be 0");
   p.SetMuR(0.5);
   CheckNearAbs(p.GetMuR(), 0.5, 1e-6, "PowderPattern::SetMuR/GetMuR mismatch");
   p.Prepare();
   Check(p.GetPowderPatternCalc().max() > 0, "PowderPattern calc with muR absorption should be non-empty");
}

ObjCryst::PowderPattern* MakePolarRatePattern(ObjCryst::Crystal& c, const REAL polarRate, const bool setBefore)
{
   using namespace ObjCryst;
   auto* p = new PowderPattern;
   p->SetRadiationType(RAD_XRAY);
   p->SetWavelength(1.54);
   if(setBefore) p->GetRadiation().SetLinearPolarRate(polarRate);
   p->SetPowderPatternPar(10 * DEG2RAD, 0.05 * DEG2RAD, 2000);
   CrystVector_REAL obs(2000);
   obs = 1;
   p->SetPowderPatternObs(obs);
   auto* phase = new PowderPatternDiffraction;
   phase->SetCrystal(c);
   phase->SetReflectionProfilePar(PROFILE_PSEUDO_VOIGT, .03 * DEG2RAD * DEG2RAD, 0, 0, 0.3, 0);
   p->AddPowderPatternComponent(*phase);
   p->Prepare();
   return p;
}

// Regression test for issue #101: changing the linear polarization rate after
// the pattern has been computed must invalidate the cached calculation.
void TestPowderPatternLinearPolarRateRecalc()
{
   using namespace ObjCryst;
   const auto cOwner = MakePbso4Crystal();
   Crystal& c = *cOwner;

   PowderPattern* p = MakePolarRatePattern(c, 0, false);
   const CrystVector_REAL before = p->GetPowderPatternCalc();
   p->GetRadiation().SetLinearPolarRate(0.95);
   const CrystVector_REAL after = p->GetPowderPatternCalc();

   PowderPattern* fresh = MakePolarRatePattern(c, 0.95, true);
   const CrystVector_REAL expected = fresh->GetPowderPatternCalc();

   Check(after.numElements() == expected.numElements(), "Polar rate pattern size mismatch");
   REAL maxChange = 0, maxDiff = 0;
   for(long i = 0; i < after.numElements(); ++i)
   {
      maxChange = std::max(maxChange, (REAL)std::fabs(after(i) - before(i)));
      maxDiff = std::max(maxDiff, (REAL)std::fabs(after(i) - expected(i)));
   }
   Check(maxChange > 1e-3 * expected.max(),
         "SetLinearPolarRate did not trigger a powder pattern recalculation");
   Check(maxDiff <= 1e-5 * expected.max(),
         "Powder pattern after SetLinearPolarRate differs from a freshly built pattern");
   delete fresh;
   delete p;
}

// GetIntensityCorr() after raising the maximum sin(theta)/lambda, without
// querying the number of reflections below it in between, must not return the
// corrections of newly included reflections from an earlier calculation
void TestPowderPatternDiffractionIntensityCorrMaxSinThetaOvLambda()
{
   using namespace ObjCryst;
   const auto cOwner = MakePbso4Crystal();
   Crystal& c = *cOwner;

   PowderPattern* p = MakePolarRatePattern(c, 0, false);
   auto& phase = dynamic_cast<PowderPatternDiffraction&>(p->GetPowderPatternComponent(0));
   p->SetMaxSinThetaOvLambda(0.5);
   const long nbHigh = phase.GetNbReflBelowMaxSinThetaOvLambda();
   phase.GetIntensityCorr();
   // change the polarization while fewer reflections are included
   p->SetMaxSinThetaOvLambda(0.25);
   const long nbLow = phase.GetNbReflBelowMaxSinThetaOvLambda();
   p->GetRadiation().SetLinearPolarRate(0.95);
   Check(phase.GetIntensityCorr().numElements() == nbLow,
         "GetIntensityCorr should list the reflections below the maximum sin(theta)/lambda");
   p->SetMaxSinThetaOvLambda(0.5);
   const CrystVector_REAL corr = phase.GetIntensityCorr();
   Check(nbLow < nbHigh, "Test setup: lowering the maximum sin(theta)/lambda should exclude reflections");
   Check(corr.numElements() == nbHigh,
         "GetIntensityCorr should list the reflections below the maximum sin(theta)/lambda");

   PowderPattern* fresh = MakePolarRatePattern(c, 0.95, true);
   auto& freshPhase = dynamic_cast<PowderPatternDiffraction&>(fresh->GetPowderPatternComponent(0));
   fresh->SetMaxSinThetaOvLambda(0.5);
   Check(freshPhase.GetNbReflBelowMaxSinThetaOvLambda() == nbHigh, "Test setup: reflection count mismatch");
   const CrystVector_REAL expected = freshPhase.GetIntensityCorr();
   for(long i = 0; i < nbHigh; ++i)
      CheckNearAbs(corr(i), expected(i), 1e-6 * std::fabs(expected(i)),
                   "Intensity correction after raising the maximum sin(theta)/lambda mismatch");
   delete fresh;
   delete p;
}

ObjCryst::TextureMarchDollase& GetMarchDollase(ObjCryst::PowderPatternDiffraction& diff)
{
   using namespace ObjCryst;
   for(long i = 0; i < diff.GetSubObjRegistry().GetNb(); ++i)
      if(auto* t = dynamic_cast<TextureMarchDollase*>(&diff.GetSubObjRegistry().GetObj(i)))
         return *t;
   throw ObjCrystException("TextureMarchDollase not found");
}

// The owner and any outside handle count the same child object. Keep each
// child after parent death and exercise its independent state.
void TestHeapBackedRadiationAndTextures()
{
   using namespace ObjCryst;
   ObjCryst::ref<Radiation> radiation;
   {
      auto pattern=make_ref<PowderPattern>();
      radiation=&pattern->GetRadiation();
      Check(radiation->ref_count()==2, "PowderPattern and caller should own the same radiation");
      Radiation replacement(RAD_XRAY, 1.25);
      pattern->SetRadiation(replacement);
      Check(&pattern->GetRadiation()==radiation.get(), "SetRadiation should preserve the child identity");
      CheckNearAbs(radiation->GetWavelength()(0), 1.25, 1e-6, "Radiation assignment should copy wavelength");
      // Copy a pattern with no components: component copy ownership is tested
      // separately once structural ownership is migrated.
      auto copy=make_ref<PowderPattern>(*pattern);
      Check(&copy->GetRadiation()!=radiation.get(), "Pattern copy should own its own radiation");
      copy->SetWavelength(1.75);
      CheckNearAbs(radiation->GetWavelength()(0), 1.25, 1e-6, "Copied radiation should not change original");
      RefinableObjClock before;
      before=pattern->GetClockPowderPatternRadiation();
      radiation->SetWavelength(1.5);
      Check(pattern->GetClockPowderPatternRadiation()>before,
            "Radiation modification should still propagate into the pattern");
   }
   Check(radiation->ref_count()==1, "Radiation should outlive the pattern via outside reference");
   radiation->SetWavelength(2.0);
   CheckNearAbs(radiation->GetPar("Wavelength").GetValue(),2.0,1e-6,
                "Detached radiation and its parameter should remain functional");

   ObjCryst::ref<TextureMarchDollase> march;
   ObjCryst::ref<TextureEllipsoid> ellipsoid;
   {
      auto diffraction=make_ref<PowderPatternDiffraction>();
      march=&GetMarchDollase(*diffraction);
      for(long i=0;i<diffraction->GetSubObjRegistry().GetNb();++i)
         if(auto* t=dynamic_cast<TextureEllipsoid*>(&diffraction->GetSubObjRegistry().GetObj(i)))
            ellipsoid=t;
      Check(static_cast<bool>(ellipsoid),"Texture ellipsoid should be present in the sub-object registry");
      Check(march->ref_count()==2 && ellipsoid->ref_count()==2,
            "Each texture should be owned by the diffraction component and outside handle");
      march->AddPhase(.25,1.1,1.,0.,0.);
   }
   Check(march->ref_count()==1 && ellipsoid->ref_count()==1,
         "Retained textures should survive diffraction component destruction");
   march->SetPhasePar(0,.3,1.2,0.,1.,0.);
   CheckNearAbs(march->GetFraction(0),.3,1e-6,"Detached texture's phase should be editable");
   ellipsoid->SetParams(1.,2.,3.,0.,0.,0.);
   bool marchRejected=false, ellipsoidRejected=false;
   try { march->GetCorr(); } catch(const ObjCrystException&) { marchRejected=true; }
   try { ellipsoid->GetCorr(); } catch(const ObjCrystException&) { ellipsoidRejected=true; }
   Check(marchRejected && ellipsoidRejected,"Texture calculation without parent data must fail safely");
   // Final handle release must destroy the texture and its owned phases.
}

// Returns a calculated pattern, with nbPhase March-Dollase phases added
// before the first calculation.
ObjCryst::PowderPattern* MakeTexturePattern(ObjCryst::Crystal& c, ObjCryst::PowderPatternDiffraction*& diff,
                                            const int nbPhase)
{
   using namespace ObjCryst;
   auto* p = new PowderPattern;
   p->SetRadiationType(RAD_XRAY);
   p->SetWavelength(1.54);
   p->SetPowderPatternPar(10 * DEG2RAD, 0.05 * DEG2RAD, 2000);
   CrystVector_REAL obs(2000);
   obs = 1;
   p->SetPowderPatternObs(obs);
   diff = new PowderPatternDiffraction;
   diff->SetCrystal(c);
   diff->SetReflectionProfilePar(PROFILE_PSEUDO_VOIGT, .03 * DEG2RAD * DEG2RAD, 0, 0, 0.3, 0);
   if(nbPhase > 0) GetMarchDollase(*diff).AddPhase(1, 0.6, 0, 0, 1);
   if(nbPhase > 1) GetMarchDollase(*diff).AddPhase(1, 1.5, 1, 0, 0);
   p->AddPowderPatternComponent(*diff);
   p->Prepare();
   p->GetPowderPatternCalc();
   return p;
}

void CheckPatternRecalculated(const CrystVector_REAL& before, const CrystVector_REAL& after,
                              const CrystVector_REAL& expected, const std::string& what)
{
   Check(after.numElements() == expected.numElements(), (what + ": pattern size mismatch").c_str());
   REAL maxChange = 0, maxDiff = 0;
   for(long i = 0; i < after.numElements(); ++i)
   {
      maxChange = std::max(maxChange, (REAL)std::fabs(after(i) - before(i)));
      maxDiff = std::max(maxDiff, (REAL)std::fabs(after(i) - expected(i)));
   }
   Check(maxChange > 1e-3 * expected.max(), (what + " did not trigger a powder pattern recalculation").c_str());
   Check(maxDiff <= 1e-5 * expected.max(), (what + ": pattern differs from a freshly built pattern").c_str());
}

// Regression test for issue #100: changing March-Dollase texture phases after
// the pattern has been computed must invalidate the cached calculation.
void TestPowderPatternTextureMarchDollaseRecalc()
{
   using namespace ObjCryst;
   const auto cOwner = MakePbso4Crystal();
   Crystal& c = *cOwner;
   PowderPatternDiffraction *diff, *diffFresh;

   PowderPattern* fresh1 = MakeTexturePattern(c, diffFresh, 1);
   PowderPattern* fresh2 = MakeTexturePattern(c, diffFresh, 2);

   PowderPattern* p = MakeTexturePattern(c, diff, 1);
   TextureMarchDollase& texture = GetMarchDollase(*diff);

   // SetPhasePar after the first calculation
   texture.SetPhasePar(0, 1, 1.5, 1, 0, 0);
   CrystVector_REAL before = p->GetPowderPatternCalc();
   texture.SetPhasePar(0, 1, 0.6, 0, 0, 1);
   CheckPatternRecalculated(before, p->GetPowderPatternCalc(), fresh1->GetPowderPatternCalc(),
                            "TextureMarchDollase::SetPhasePar");

   // AddPhase after the texture correction has been calculated
   before = p->GetPowderPatternCalc();
   texture.AddPhase(1, 1.5, 1, 0, 0);
   CheckPatternRecalculated(before, p->GetPowderPatternCalc(), fresh2->GetPowderPatternCalc(),
                            "TextureMarchDollase::AddPhase");

   delete p;
   delete fresh2;
   delete fresh1;
}

bool HasPar(const ObjCryst::RefinableObj& obj, const std::string& name)
{
   for(long i = 0; i < obj.GetNbPar(); ++i)
      if(obj.GetPar(i).GetName() == name) return true;
   return false;
}

void TestTextureMarchDollaseDeletePhase()
{
   using namespace ObjCryst;
   const auto cOwner = MakePbso4Crystal();
   Crystal& c = *cOwner;
   PowderPatternDiffraction *diff, *diffFresh;

   PowderPattern* fresh0 = MakeTexturePattern(c, diffFresh, 0);
   PowderPattern* fresh1 = MakeTexturePattern(c, diffFresh, 1);

   PowderPattern* p = MakeTexturePattern(c, diff, 2);
   TextureMarchDollase& texture = GetMarchDollase(*diff);
   texture.AddPhase(0.5, 0.8, 1, 1, 0);
   const long nbPar = texture.GetNbPar();

   // Delete the middle phase: the last one must be renamed to index 1
   CrystVector_REAL before = p->GetPowderPatternCalc();
   ObjCryst::ref<RefinablePar> deleted(&texture.GetPar("MarchCoeff_1"));
   RefinableObj proxyHolder;
   proxyHolder.AddPar(texture,false);
   ObjCryst::ref<RefinablePar> deletedProxy(&proxyHolder.GetPar(deleted->GetPointer()));
   texture.DeletePhase(1);
   Check(deleted->GetPointer()==nullptr && deletedProxy->GetPointer()==nullptr,
         "Deleting a texture phase must invalidate retained parameter and aliases");
   Check(texture.GetNbPhase() == 2, "DeletePhase did not remove the phase");
   Check(texture.GetNbPar() == nbPar - 5, "DeletePhase did not remove the 5 phase parameters");
   CheckNearAbs(texture.GetMarchCoeff(1), 0.8, 1e-6, "DeletePhase removed the wrong phase");
   for(const char* name : {"Fraction_1", "MarchCoeff_1", "H_1", "K_1", "L_1"})
      Check(HasPar(texture, name), "DeletePhase did not rename the following phase parameters");
   Check(!HasPar(texture, "Fraction_2"), "DeletePhase left a stale parameter name");
   CheckNearAbs(texture.GetPar("MarchCoeff_1").GetValue(), 0.8, 1e-6,
                "Renamed parameter does not point to the right phase");
   const CrystVector_REAL after = p->GetPowderPatternCalc();
   REAL maxChange = 0;
   for(long i = 0; i < after.numElements(); ++i)
      maxChange = std::max(maxChange, (REAL)std::fabs(after(i) - before(i)));
   Check(maxChange > 1e-3 * after.max(), "DeletePhase did not trigger a powder pattern recalculation");

   // Adding a phase again must not create '~'-suffixed names
   texture.AddPhase(0.5, 0.8, 1, 1, 0);
   Check(HasPar(texture, "Fraction_2"), "AddPhase after DeletePhase used an unexpected name");
   texture.DeletePhase(2);

   // Delete back down to a single phase, then to no texture at all
   texture.DeletePhase(1);
   CheckPatternRecalculated(before, p->GetPowderPatternCalc(), fresh1->GetPowderPatternCalc(),
                            "TextureMarchDollase::DeletePhase");
   before = p->GetPowderPatternCalc();
   texture.DeletePhase(0);
   Check(texture.GetNbPhase() == 0 && texture.GetNbPar() == 0,
         "DeletePhase did not remove the last phase");
   CheckPatternRecalculated(before, p->GetPowderPatternCalc(), fresh0->GetPowderPatternCalc(),
                            "TextureMarchDollase::DeletePhase (last phase)");

   bool thrown = false;
   try { texture.DeletePhase(0); }
   catch(const ObjCrystException&) { thrown = true; }
   Check(thrown, "DeletePhase with an invalid index should throw");

   delete p;
   delete fresh1;
   delete fresh0;
}

void TestPowderPatternDiffractionLeBailFhklObsSq()
{
   using namespace ObjCryst;
   const auto cOwner = MakePbso4Crystal();
   Crystal& c = *cOwner;

   PowderPattern p;
   p.SetRadiationType(RAD_XRAY);
   p.SetWavelength("CuA1");
   p.SetPowderPatternPar(10 * DEG2RAD, 0.02 * DEG2RAD, 4000);
   CrystVector_REAL obs(4000);
   obs = 1;
   p.SetPowderPatternObs(obs);

   auto* phase = new PowderPatternDiffraction;
   phase->SetCrystal(c);
   phase->SetReflectionProfilePar(PROFILE_PSEUDO_VOIGT, .03 * DEG2RAD * DEG2RAD, 0, 0, 0.3, 0);
   p.AddPowderPatternComponent(*phase);
   p.Prepare();

   Check(!phase->GetExtractionMode(), "Extraction mode should be disabled by default");
   phase->SetExtractionMode(true, true);
   Check(phase->GetExtractionMode(), "Extraction mode should be enabled");
   phase->ExtractLeBail(1);
   Check(phase->HasFhklObsSq(), "Le Bail extraction should populate FhklObsSq");

   const unsigned long nbrefl = phase->GetNbReflBelowMaxSinThetaOvLambda();
   Check(nbrefl > 0, "Le Bail test requires at least one reflection");
   const CrystVector_REAL extracted = phase->GetFhklObsSq();
   Check(static_cast<unsigned long>(extracted.numElements()) == nbrefl,
         "Extracted FhklObsSq size mismatch");

   CrystVector_REAL assigned(nbrefl);
   for(unsigned long i = 0; i < nbrefl; ++i) assigned(i) = extracted(i) + 1.0;
   phase->SetFhklObsSq(assigned);
   const CrystVector_REAL assignedOut = phase->GetFhklObsSq();
   Check(static_cast<unsigned long>(assignedOut.numElements()) == nbrefl,
         "Assigned FhklObsSq size mismatch");
   const unsigned long nbcheck = (nbrefl < 5) ? nbrefl : 5;
   for(unsigned long i = 0; i < nbcheck; ++i)
      CheckNearAbs(assignedOut(i), assigned(i), 1e-10, "Assigned FhklObsSq value mismatch");

   CrystVector_REAL negative = assigned;
   negative(0) = -1.0;
   bool negativeThrown = false;
   try
   {
      phase->SetFhklObsSq(negative);
   }
   catch(const ObjCrystException&)
   {
      negativeThrown = true;
   }
   Check(negativeThrown, "SetFhklObsSq should reject negative intensities");

   phase->SetExtractionMode(false);
   Check(!phase->GetExtractionMode(), "Extraction mode should be disabled after request");
}

void TestPowderPatternDiffractionSetFhklObsSqRecalc()
{
   using namespace ObjCryst;
   const auto cOwner = MakePbso4Crystal();
   Crystal& c = *cOwner;

   PowderPattern p;
   p.SetRadiationType(RAD_XRAY);
   p.SetWavelength("CuA1");
   p.SetPowderPatternPar(10 * DEG2RAD, 0.02 * DEG2RAD, 4000);
   CrystVector_REAL obs(4000);
   obs = 1;
   p.SetPowderPatternObs(obs);

   auto* phase = new PowderPatternDiffraction;
   phase->SetCrystal(c);
   phase->SetReflectionProfilePar(PROFILE_PSEUDO_VOIGT, .03 * DEG2RAD * DEG2RAD, 0, 0, 0.3, 0);
   p.AddPowderPatternComponent(*phase);
   p.Prepare();
   phase->SetExtractionMode(true, true);

   const long nbrefl = phase->GetNbReflBelowMaxSinThetaOvLambda();
   CrystVector_REAL f2(nbrefl);
   for(long i = 0; i < nbrefl; ++i) f2(i) = 10 + i % 7;
   phase->SetFhklObsSq(f2);
   const CrystVector_REAL before = p.GetPowderPatternCalc();
   Check(before.max() > 0, "Calculated pattern from FhklObsSq is empty");

   // the pattern was calculated already: it must follow the new intensities
   for(long i = 0; i < nbrefl; ++i) f2(i) *= 2;
   phase->SetFhklObsSq(f2);
   const CrystVector_REAL after = p.GetPowderPatternCalc();
   for(long i = 0; i < before.numElements(); ++i)
      CheckNearAbs(after(i), 2 * before(i), 1e-4 * before.max(),
                   "Calculated pattern did not follow SetFhklObsSq");
}

// SetFhklObsSq() with a negative or non-finite value raises and changes nothing
void TestPowderPatternDiffractionSetFhklObsSqInvalid()
{
   using namespace ObjCryst;
   const auto cOwner = MakePbso4Crystal();
   Crystal& c = *cOwner;

   PowderPattern p;
   p.SetRadiationType(RAD_XRAY);
   p.SetWavelength("CuA1");
   p.SetPowderPatternPar(10 * DEG2RAD, 0.02 * DEG2RAD, 4000);
   CrystVector_REAL obs(4000);
   obs = 1;
   p.SetPowderPatternObs(obs);

   auto* phase = new PowderPatternDiffraction;
   phase->SetCrystal(c);
   phase->SetReflectionProfilePar(PROFILE_PSEUDO_VOIGT, .03 * DEG2RAD * DEG2RAD, 0, 0, 0.3, 0);
   p.AddPowderPatternComponent(*phase);
   p.Prepare();
   phase->SetExtractionMode(true, true);

   const long nbrefl = phase->GetNbReflBelowMaxSinThetaOvLambda();
   CrystVector_REAL f2(nbrefl);
   for(long i = 0; i < nbrefl; ++i) f2(i) = 10 + i % 7;
   phase->SetFhklObsSq(f2);
   const CrystVector_REAL calc = p.GetPowderPatternCalc();

   // an invalid value in the middle, after valid ones. Without NaN and
   // infinity with -ffast-math, which lets std::isfinite() always be true
   std::vector<REAL> invalids = {-1};
#ifndef __FAST_MATH__
   invalids.push_back(NAN);
   invalids.push_back(INFINITY);
#endif
   for(const REAL invalid : invalids)
   {
      CrystVector_REAL bad(nbrefl);
      for(long i = 0; i < nbrefl; ++i) bad(i) = 2 * f2(i);
      bad(nbrefl / 2) = invalid;
      bool thrown = false;
      try
      {
         phase->SetFhklObsSq(bad);
      }
      catch(const ObjCrystException&)
      {
         thrown = true;
      }
      Check(thrown, "SetFhklObsSq should reject a negative or non-finite intensity");
      const CrystVector_REAL& stored = phase->ScatteringData::GetFhklObsSq();
      for(long i = 0; i < nbrefl; ++i)
         CheckNearAbs(stored(i), f2(i), 1e-12, "Rejected SetFhklObsSq changed the intensities");
      const CrystVector_REAL after = p.GetPowderPatternCalc();
      for(long i = 0; i < calc.numElements(); ++i)
         CheckNearAbs(after(i), calc(i), 1e-6 * calc.max(), "Rejected SetFhklObsSq changed the pattern");
   }
}

void TestPowderPatternDiffractionFhklObsSqNewReflections()
{
   using namespace ObjCryst;
   const auto cOwner = MakePbso4Crystal();
   Crystal& c = *cOwner;

   PowderPattern p;
   p.SetRadiationType(RAD_XRAY);
   p.SetWavelength("CuA1");
   p.SetPowderPatternPar(10 * DEG2RAD, 0.02 * DEG2RAD, 4000);
   CrystVector_REAL obs(4000);
   obs = 1;
   p.SetPowderPatternObs(obs);

   auto* phase = new PowderPatternDiffraction;
   phase->SetCrystal(c);
   phase->SetReflectionProfilePar(PROFILE_PSEUDO_VOIGT, .03 * DEG2RAD * DEG2RAD, 0, 0, 0.3, 0);
   p.AddPowderPatternComponent(*phase);
   p.Prepare();
   phase->SetExtractionMode(true, true);

   const long nbrefl0 = phase->GetNbReflBelowMaxSinThetaOvLambda();
   CrystVector_REAL f2(nbrefl0);
   for(long i = 0; i < nbrefl0; ++i) f2(i) = 10 + i;
   phase->SetFhklObsSq(f2);
   std::map<std::tuple<long, long, long>, REAL> f2ByHkl;
   for(long i = 0; i < nbrefl0; ++i)
      f2ByHkl[std::make_tuple(std::lround(phase->GetH()(i)), std::lround(phase->GetK()(i)),
                              std::lround(phase->GetL()(i)))] = f2(i);

   // A slightly larger cell has a few more reflections in the angle range, and
   // since the list is sorted by sin(theta)/lambda, they are inserted inside
   // it: the intensities must follow their HKL, not their position, and the
   // new reflections start at 100.
   RefinablePar& a = c.GetPar("a");
   a.SetValue(1.02 * a.GetValue());
   const CrystVector_REAL calc = p.GetPowderPatternCalc();
   const long nbrefl1 = phase->GetNbRefl();
   Check(nbrefl1 > nbrefl0, "Test setup: the cell change should add reflections");

   // the intensities used for the calculation, not the copy of the last
   // SetFhklObsSq that PowderPatternDiffraction::GetFhklObsSq() returns
   const CrystVector_REAL& f2new = phase->ScatteringData::GetFhklObsSq();
   Check(f2new.numElements() == nbrefl1, "FhklObsSq not resized to the new reflections");
   long nbNewInside = 0;
   for(long i = 0; i < nbrefl1; ++i)
   {
      const auto pos = f2ByHkl.find(std::make_tuple(std::lround(phase->GetH()(i)), std::lround(phase->GetK()(i)),
                                                    std::lround(phase->GetL()(i))));
      if(pos == f2ByHkl.end())
      {
         CheckNearAbs(f2new(i), 100, 1e-10, "New reflection does not start at FhklObsSq=100");
         if(i < nbrefl0) ++nbNewInside;
      }
      else
         CheckNearAbs(f2new(i), pos->second, 1e-10, "FhklObsSq of a reflection changed with the reflection list");
   }
   Check(nbNewInside > 0, "Test setup: no new reflection inserted inside the list");
   for(long i = 0; i < calc.numElements(); ++i)
      Check(std::isfinite(calc(i)), "Calculated pattern is not finite after adding reflections");
}

void TestPowderPatternDiffractionReflProfiles()
{
   using namespace ObjCryst;
   const auto cOwner = MakePbso4Crystal();
   Crystal& c = *cOwner;

   PowderPattern p;
   p.SetRadiationType(RAD_XRAY);
   p.SetWavelength("CuA1");
   p.SetPowderPatternPar(10 * DEG2RAD, 0.02 * DEG2RAD, 4000);
   CrystVector_REAL obs(4000);
   obs = 1;
   p.SetPowderPatternObs(obs);

   auto* phase = new PowderPatternDiffraction;
   phase->SetCrystal(c);
   phase->SetReflectionProfilePar(PROFILE_PSEUDO_VOIGT, .03 * DEG2RAD * DEG2RAD, 0, 0, 0.3, 0);
   p.AddPowderPatternComponent(*phase);
   p.Prepare();
   phase->SetExtractionMode(true, true);

   const long nbrefl = phase->GetNbReflBelowMaxSinThetaOvLambda();
   CrystVector_REAL f2(nbrefl);
   for(long i = 0; i < nbrefl; ++i) f2(i) = 1 + i % 5;
   phase->SetFhklObsSq(f2);
   const CrystVector_REAL calc = phase->GetPowderPatternCalc();

   // in extraction mode, the calculated pattern of the phase is the sum of
   // |F|^2 * correction * multiplicity * profile over its reflections
   const CrystVector_REAL corr = phase->GetIntensityCorr();
   const CrystVector_int mult = phase->GetMultiplicity();
   CrystVector_REAL rebuilt(calc.numElements());
   rebuilt = 0;
   long nbprofiles = 0;
   for(long i = 0; i < nbrefl; ++i)
   {
      long first;
      const CrystVector_REAL& profile = phase->GetReflProfile(i, first);
      for(long j = 0; j < profile.numElements(); ++j)
         rebuilt(first + j) += f2(i) * corr(i) * mult(i) * profile(j);
      if(profile.numElements() > 0) ++nbprofiles;
   }
   Check(nbprofiles > 5, "Too few reflection profiles on the pattern");
   for(long i = 0; i < calc.numElements(); ++i)
      CheckNearAbs(rebuilt(i), calc(i), 1e-4 * calc.max(),
                   "Pattern rebuilt from reflection profiles mismatch");

   // Reflections at the same position are calculated with the profile of the
   // first of them, which GetReflProfile() returns for all of them: with only
   // the second of such a group non-zero, its profile still gives the pattern.
   long second = -1;
   for(long i = 1; (i < nbrefl) && (second < 0); ++i)
   {
      long first0, first1;
      if(&phase->GetReflProfile(i - 1, first0) == &phase->GetReflProfile(i, first1)) second = i;
   }
   Check(second > 0, "Test setup: no reflections at the same position");
   f2 = 0;
   f2(second) = 1;
   phase->SetFhklObsSq(f2);
   const CrystVector_REAL calcSecond = phase->GetPowderPatternCalc();
   long first;
   const CrystVector_REAL profile = phase->GetReflProfile(second, first);
   rebuilt = 0;
   for(long j = 0; j < profile.numElements(); ++j)
      rebuilt(first + j) = corr(second) * mult(second) * profile(j);
   for(long i = 0; i < calcSecond.numElements(); ++i)
      CheckNearAbs(rebuilt(i), calcSecond(i), 1e-6 * calcSecond.max(),
                   "Pattern of the second reflection of a group mismatch");

   bool outOfRangeThrown = false;
   try
   {
      long first;
      phase->GetReflProfile(phase->GetNbRefl(), first);
   }
   catch(const ObjCrystException&)
   {
      outOfRangeThrown = true;
   }
   Check(outOfRangeThrown, "GetReflProfile should reject an out-of-range reflection");
}

void TestPowderPatternImport()
{
   using namespace ObjCryst;
   PowderPattern p;
   p.SetRadiationType(RAD_XRAY);
   p.SetWavelength("CuA1");
   p.ImportPowderPatternFullprof("../../ObjCryst/example/pbso4/xray-pattern.dat");
   Check(p.GetNbPoint() > 1000, "Imported powder pattern should contain many points");
   Check(p.GetPowderPatternObs().numElements() == p.GetNbPoint(), "Imported powder pattern size mismatch");
   p.SetSigmaToSqrtIobs();
   p.SetWeightToInvSigmaSq();
   Check(p.GetPowderPatternObsSigma().numElements() == p.GetNbPoint(), "Sigma vector size mismatch");
}

void TestScatteringCorrSubclasses()
{
   using namespace ObjCryst;
   const auto cOwner = MakePbso4Crystal();
   Crystal& c = *cOwner;
   DiffractionDataSingleCrystal sc(c, false);
   sc.SetRadiationType(RAD_XRAY);
   sc.SetWavelength(1.54056);
   sc.GenHKLFullSpace2(0.35, true);

   LorentzCorr lorentz(sc);
   Check(lorentz.GetCorr().numElements() == sc.GetNbRefl(), "LorentzCorr size mismatch");
   Check(lorentz.GetCorr().min() > 0, "LorentzCorr values should be positive");

   PolarizationCorr polar(sc);
   Check(polar.GetCorr().numElements() == sc.GetNbRefl(), "PolarizationCorr size mismatch");
   Check(polar.GetCorr().min() > 0, "PolarizationCorr values should be positive");

   PowderSlitApertureCorr slit(sc);
   Check(slit.GetCorr().numElements() == sc.GetNbRefl(), "PowderSlitApertureCorr size mismatch");
   Check(slit.GetCorr().min() > 0, "PowderSlitApertureCorr values should be positive");

   TextureEllipsoid ellipsoid(sc, 1, 2, 3, 0.1, 0.2, 0.3);
   const CrystVector_REAL& ellipsoidCorr = ellipsoid.GetCorr();
   const long nbReflUsed = sc.GetNbReflBelowMaxSinThetaOvLambda();
   CrystVector_REAL expectedCorr(nbReflUsed);
   REAL correctionSum = 0;
   for(long i = 0; i < nbReflUsed; ++i)
   {
      const REAL h = sc.GetH()(i);
      const REAL k = sc.GetK()(i);
      const REAL l = sc.GetL()(i);
      const REAL d = 1.0 / (2 * sc.GetSinThetaOverLambda()(i));
      REAL argument = (h * h + 2 * k * k + 3 * l * l +
                       0.2 * h * k + 0.4 * h * l + 0.6 * k * l) *
                      (0.001 * d * d);
      if(argument < 0) argument = 0;
      expectedCorr(i) = std::pow(static_cast<float>(1 + argument), -1.5f);
      correctionSum += expectedCorr(i);
   }
   const REAL normalization = nbReflUsed / correctionSum;
   for(long i = 0; i < nbReflUsed; ++i)
      CheckNearAbs(ellipsoidCorr(i), expectedCorr(i) * normalization, 1e-6,
                   "TextureEllipsoid should use each reflection's H, K, and L indices");
}

void TestReflectionProfilePseudoVoigt()
{
   using namespace ObjCryst;
   ReflectionProfilePseudoVoigt profile;
   profile.SetProfilePar(.03f * DEG2RAD * DEG2RAD, 0, 0, 0.5f, 0);

   const REAL center = 30 * DEG2RAD;
   const REAL width = profile.GetFullProfileWidth(0.01f, center, 1, 0, 0);
   Check(width > 0, "PseudoVoigt full profile width should be positive");

   const CrystVector_REAL x = MakePowderPatternXGrid(center - width, width / 20, 41);
   const CrystVector_REAL prof = profile.GetProfile(x, center, 1, 0, 0);
   Check(prof.numElements() == x.numElements(), "PseudoVoigt profile size mismatch");
   Check(prof.max() > 0, "PseudoVoigt profile should be positive somewhere");
   for(long i = 0; i < prof.numElements(); ++i)
      Check(std::isfinite(prof(i)), "PseudoVoigt profile should be finite everywhere");
}

void TestReflectionProfilePseudoVoigtTCH()
{
   using namespace ObjCryst;
   ReflectionProfilePseudoVoigtTCH profile;
   Check(!profile.IsAnisotropic(), "TCH pseudo-Voigt should be isotropic");

   const REAL center=30*DEG2RAD;
   const REAL hg=.08f*DEG2RAD;
   const REAL hl=.04f*DEG2RAD;
   profile.SetProfilePar(hg*hg,0,0,0,0,hl);
   const REAL hg2=hg*hg;
   const REAL hl2=hl*hl;
   const REAL h5=hg2*hg2*hg+2.69269f*hg2*hg2*hl
                 +2.42843f*hg2*hg*hl2+4.47163f*hg2*hl2*hl
                 +0.07842f*hg*hl2*hl2+hl2*hl2*hl;
   const REAL expectedFwhm=pow(h5,(REAL).2);
   CheckNearAbs(profile.GetFullProfileWidth(.5,center,1,0,0),expectedFwhm,1e-9,
                "TCH profile should have the calculated common FWHM");

   CrystVector_REAL x(3);
   x(0)=center-expectedFwhm/2;
   x(1)=center;
   x(2)=center+expectedFwhm/2;
   const CrystVector_REAL prof=profile.GetProfile(x,center,1,0,0);
   CheckNearAbs(prof(0)/prof(1),.5,2e-5,
                "TCH profile should be half-height at -FWHM/2");
   CheckNearAbs(prof(2)/prof(1),.5,2e-5,
                "TCH profile should be half-height at +FWHM/2");

   profile.SetProfilePar(hg*hg);
   CheckNearAbs(profile.GetFullProfileWidth(.5,center,1,0,0),hg,1e-9,
                "TCH pure-Gaussian limit should retain H_G");
   profile.SetProfilePar(0,0,0,0,0,hl);
   CheckNearAbs(profile.GetFullProfileWidth(.5,center,1,0,0),hl,1e-9,
                "TCH pure-Lorentzian limit should retain H_L");
}

void TestReflectionProfileDoubleExponentialPseudoVoigt()
{
   using namespace ObjCryst;
   // This profile needs a unit cell to compute d_hkl for each reflection;
   // without one, the instrument parameters divide by a zero d-spacing.
   const auto cOwner = MakePbso4Crystal();
   Crystal& c = *cOwner;
   ReflectionProfileDoubleExponentialPseudoVoigt profile(c);
   Check(!profile.IsAnisotropic(), "DoubleExponentialPseudoVoigt should not be anisotropic by default");

   const REAL center = 0;
   const REAL h = 1, k = 1, l = 1;
   // Use a modest, fixed-size grid rather than GetFullProfileWidth(): the
   // latter's search loop assumes a d-spacing scale inconsistent with
   // GetProfile()'s and is not reliable for arbitrary instrument parameters.
   const CrystVector_REAL x = MakePowderPatternXGrid(center - 1.0, 0.01, 201);
   const CrystVector_REAL prof = profile.GetProfile(x, center, h, k, l);
   Check(prof.numElements() == x.numElements(), "DoubleExponentialPseudoVoigt profile size mismatch");
   for(long i = 0; i < prof.numElements(); ++i)
      Check(std::isfinite(prof(i)), "DoubleExponentialPseudoVoigt profile should be finite everywhere");
}

void TestReflectionProfileCellLifetime()
{
   using namespace ObjCryst;
   auto profile=make_ref<ReflectionProfileDoubleExponentialPseudoVoigt>();
   const auto x=MakePowderPatternXGrid(-1.,.01,201);
   {
      UnitCell cell(5.,6.,7.,"P 1");
      profile->SetUnitCell(cell);
      const REAL before=profile->GetProfile(x,0.,1.,0.,0.)(100);
      cell.GetPar("a").SetValue(8.);
      const REAL after=profile->GetProfile(x,0.,1.,0.,0.)(100);
      Check(std::isfinite(after) && std::abs(after-before) > 1e-6,
            "A borrowed cell must still supply live lattice changes");
      {
         PowderPatternDiffraction noCrystal;
         noCrystal.SetProfile(profile.get());
      }
      CheckNearAbs(profile->GetProfile(x,0.,1.,0.,0.)(100),after,0.,
                   "A phase without crystal must not change the cell of its profile");
   }
   ObjCryst::ref<ReflectionProfileDoubleExponentialPseudoVoigt> copy(profile->CreateCopy());
   string message, widthMessage;
   try { copy->GetProfile(x,0.,1.,0.,0.); } catch(const ObjCrystException &e) { message=e.message; }
   try { profile->GetFullProfileWidth(.04,0.,1.,0.,0.); } catch(const ObjCrystException &e) { widthMessage=e.message; }
   Check(message=="This ReflectionProfileDoubleExponentialPseudoVoigt needs its UnitCell, which was deleted or never set"
         && widthMessage==message,"Both calculations must reject a deleted cell, including after a copy");

   // The phase gives its crystal to the profile, whatever is set first
   const auto crystalOwner = make_ref<Crystal>(7.,6.,5.,"P 1");
   Crystal& crystal = *crystalOwner;
   const REAL expected=ReflectionProfileDoubleExponentialPseudoVoigt(crystal).GetProfile(x,0.,1.,0.,0.)(100);
   PowderPatternDiffraction phase;
   phase.SetProfile(profile.get());
   phase.SetCrystal(crystal);
   CheckNearAbs(profile->GetProfile(x,0.,1.,0.,0.)(100),expected,0.,"SetCrystal() must give the cell to the profile");
   auto other=make_ref<ReflectionProfileDoubleExponentialPseudoVoigt>();
   phase.SetProfile(other.get());
   CheckNearAbs(other->GetProfile(x,0.,1.,0.,0.)(100),expected,0.,"SetProfile() must give the cell to the profile");
}

void TestPowderCrystalLifetime()
{
   using namespace ObjCryst;
   const long nbObject=gRefinableObjRegistry.GetNb();
   {
      auto pattern=make_ref<PowderPattern>();
      pattern->SetWavelength("CuA1");
      pattern->SetPowderPatternPar(10*DEG2RAD,.04*DEG2RAD,2000);
      auto phase=make_ref<PowderPatternDiffraction>();
      auto crystal=MakePbso4Crystal();
      const Crystal *const pCrystal=crystal.get();
      phase->SetCrystal(*crystal);
      phase->SetProfile(make_ref<ReflectionProfileDoubleExponentialPseudoVoigt>(*crystal).get());
      crystal.reset();
      pattern->AddPowderPatternComponent(*phase);
      pattern->Prepare();
      CrystVector_REAL intensities(phase->GetNbReflBelowMaxSinThetaOvLambda());
      intensities=23.;
      phase->SetFhklObsSq(intensities);
      Check(pCrystal->ref_count()==2,"The phase and its extracted data should keep the crystal");
      Check(std::isfinite(pattern->GetPowderPatternCalc().max()),"The pattern should remain usable");

      auto copy=make_ref<PowderPatternDiffraction>(*phase);
      Check(pCrystal->ref_count()==3 && &copy->GetCrystal()==pCrystal,"A copied phase should keep the crystal");
      pattern.reset();
      phase.reset();
      Check(pCrystal->ref_count()==1 && pCrystal->GetClientRegistry().GetNb()==1,"Only the copy should use the crystal");

      // The profile uses the unit cell, so the last crystal must live until it is updated
      auto next=make_ref<Crystal>(7.,6.,5.,"P 1");
      const long nbCrystal=gCrystalRegistry.GetNb();
      copy->SetCrystal(*next);
      Check(gCrystalRegistry.GetNb()==nbCrystal-1,"The previous crystal should be deleted");
      const auto x=MakePowderPatternXGrid(-1.,.01,201);
      Check(std::isfinite(copy->GetProfile().GetProfile(x,0.,1.,0.,0.)(100)),"The profile should use the new unit cell");
   }
   Check(gRefinableObjRegistry.GetNb()==nbObject,"Some objects are still alive");
}

void TestPowderLeBailOwnershipAndXML()
{
   using namespace ObjCryst;
   const auto crystalOwner = MakePbso4Crystal();
   Crystal& crystal = *crystalOwner;
   crystal.SetName("Le Bail XML PbSO4");
   const auto nextCrystalOwner = make_ref<Crystal>(7.,6.,5.,"P 1");
   Crystal& nextCrystal = *nextCrystalOwner;
   const auto total=gDiffractionDataSingleCrystalRegistry.GetNb();
   ObjCryst::ref<DiffractionDataSingleCrystal> extracted;
   {
      PowderPattern pattern;
      pattern.SetWavelength("CuA1");
      pattern.SetPowderPatternPar(10*DEG2RAD,.04*DEG2RAD,2000);
      auto phase=make_ref<PowderPatternDiffraction>();
      phase->SetCrystal(crystal);
      pattern.AddPowderPatternComponent(*phase);
      pattern.Prepare();
      CrystVector_REAL intensities(phase->GetNbReflBelowMaxSinThetaOvLambda());
      Check(intensities.numElements()>0,"Le Bail fixture requires reflections");
      intensities=23.;
      phase->SetFhklObsSq(intensities);
      auto &clients=crystal.GetClientRegistry();
      for(int i=0;i<clients.GetNb();++i)
         if(auto *data=dynamic_cast<DiffractionDataSingleCrystal*>(&clients.GetObj(i))) extracted=data;
      Check(extracted && extracted->ref_count()==2 && gDiffractionDataSingleCrystalRegistry.GetNb()==total,
            "Extracted data must be retained by the phase and excluded from the global single-crystal registry");
      auto tof=make_ref<ReflectionProfileDoubleExponentialPseudoVoigt>(crystal);
      tof->GetPar("Alpha1").SetValue(.12);
      phase->SetProfile(tof.get());
      std::ostringstream saved;
      phase->XMLOutput(saved);
      {
         PowderPatternDiffraction restored;
         std::istringstream xml(saved.str());
         const XMLCrystTag tag(xml);
         restored.XMLInput(xml,tag);
         auto *restoredTOF=dynamic_cast<ReflectionProfileDoubleExponentialPseudoVoigt*>(&restored.GetProfile());
         Check(restoredTOF && restored.GetSubObjRegistry().Find(restoredTOF)>=0,
               "XML must install the TOF profile in the phase registry");
         CheckNearAbs(restoredTOF->GetPar("Alpha1").GetValue(),.12,1e-6,"XML must preserve the profile parameters");
         const RefinableObjClock before=restored.GetClockMaster();
         restoredTOF->GetPar("Alpha1").SetValue(.13);
         Check(restored.GetClockMaster()>before,"The XML-loaded profile must update the phase clock");
         const auto x=MakePowderPatternXGrid(-1.,.01,201);
         Check(std::isfinite(restoredTOF->GetProfile(x,0.,1.,0.,0.)(100)),
               "The profile restored from XML must have a live cell");
         Check(restored.GetFhklObsSq().numElements()==intensities.numElements(),
               "XML must restore the extracted reflections");
         CheckNearAbs(restored.GetFhklObsSq()(0),23.,0.,"XML must preserve extracted intensities");
      }
      Check(clients.GetNb()==2,"Destroying an XML-loaded phase must remove its extracted data and phase from the crystal");
      pattern.RemovePowderPatternComponent(*phase);
      phase->SetCrystal(nextCrystal);
      Check(phase->HasFhklObsSq() && extracted->ref_count()==2 && &extracted->GetCrystal()==&nextCrystal,
            "The extracted data must be kept, and use the new crystal of the phase");
   }
   CheckNearAbs(extracted->GetFhklObsSq()(0),23.,0.,"An independently retained dataset must survive its former phase");
   Check(crystal.GetClientRegistry().GetNb()==0 && nextCrystal.GetClientRegistry().GetNb()==1,
         "Only the retained dataset should still be registered, with the new crystal");
   extracted.reset();
   Check(nextCrystal.GetClientRegistry().GetNb()==0 && gDiffractionDataSingleCrystalRegistry.GetNb()==total,
         "Final release must remove the dataset from the live crystal's clients");
}

void TestReflectionProfilePseudoVoigtAnisotropicDirect()
{
   using namespace ObjCryst;
   ReflectionProfilePseudoVoigtAnisotropic parameterProfile;
   const REAL w = 1e-6f;
   const REAL p = 2e-6f;
   parameterProfile.SetProfilePar(w, 0, 0, p);
   CheckNearAbs(parameterProfile.GetPar("P").GetValue(), p, 1e-12,
                "Anisotropic SetProfilePar should assign Gaussian P");
   CheckNearAbs(parameterProfile.GetPar("Asym0").GetValue(), 1, 1e-12,
                "Anisotropic SetProfilePar should default to symmetric Asym0");

   const REAL wavelength = 1.54056f;
   const REAL xMin = 10 * DEG2RAD;
   const REAL step = 0.05f * DEG2RAD;
   const unsigned long nbPoint = 240;
   const REAL xMax = xMin + step * static_cast<REAL>(nbPoint - 1);
   const CrystVector_REAL patternX = MakePowderPatternXGrid(xMin, step, nbPoint);

   const auto cOwner = MakePbso4Crystal();
   Crystal& c = *cOwner;
   DiffractionDataSingleCrystal sc(c, false);
   sc.SetRadiationType(RAD_XRAY);
   sc.SetWavelength(wavelength);
   sc.GenHKLFullSpace2(0.32f, true);

   ReflectionProfilePseudoVoigtAnisotropic profile = MakePbso4AnisotropicProfile();

   const auto& h = sc.GetH();
   const auto& k = sc.GetK();
   const auto& l = sc.GetL();
   const auto& stol = sc.GetSinThetaOverLambda();

   unsigned long computedProfiles = 0;
   for(long i = 0; i < sc.GetNbRefl(); ++i)
   {
      const REAL center = StolToTwoTheta(stol(i), wavelength);
      if(center < xMin || center > xMax) continue;

      const REAL halfwidth = profile.GetFullProfileWidth(0.04f, center, h(i), k(i), l(i)) * 5.0f;
      Check(std::isfinite(halfwidth), "Direct anisotropic profile halfwidth is not finite");
      Check(halfwidth > 0, "Direct anisotropic profile halfwidth should be positive");

      long first = static_cast<long>((center - halfwidth - xMin) / step) - 1;
      long last = static_cast<long>((center + halfwidth - xMin) / step) + 1;
      if(last < 0 || first >= static_cast<long>(nbPoint)) continue;
      if(first < 0) first = 0;
      if(last >= static_cast<long>(nbPoint)) last = static_cast<long>(nbPoint) - 1;

      CrystVector_REAL vx(last - first + 1);
      for(long j = first; j <= last; ++j) vx(j - first) = patternX(j);

      const CrystVector_REAL reflProfile = profile.GetProfile(vx, center, h(i), k(i), l(i));
      Check(reflProfile.numElements() == vx.numElements(), "Direct anisotropic profile size mismatch");
      Check(reflProfile.max() > 0, "Direct anisotropic profile should have positive intensity");
      for(long j = 0; j < reflProfile.numElements(); ++j)
      {
         Check(std::isfinite(reflProfile(j)), "Direct anisotropic profile contains non-finite values");
      }
      ++computedProfiles;
   }
   Check(computedProfiles > 0, "Direct anisotropic profile test did not compute any in-range reflections");
}

void TestPowderGroundTruthXrayPseudoVoigtGaussian()
{
   using namespace ObjCryst;
   auto* profile = new ReflectionProfilePseudoVoigt();
   profile->SetProfilePar(.03f * DEG2RAD * DEG2RAD, 0, 0, 0.0f, 0);
   ComparePowderSimulationToGroundTruth(RAD_XRAY, 1.54056f, profile,
                                        "powder-groundtruth-xray-pv-gaussian",
                                        "../../test/data/ground_truth/powder_xray_pv_gaussian_pbso4.txt",
                                        kPowderGroundTruthAbsTol, kPowderGroundTruthRelTol);
}

void TestPowderGroundTruthXrayPseudoVoigtLorentzian()
{
   using namespace ObjCryst;
   auto* profile = new ReflectionProfilePseudoVoigt();
   profile->SetProfilePar(.03f * DEG2RAD * DEG2RAD, 0, 0, 1.0f, 0);
   ComparePowderSimulationToGroundTruth(RAD_XRAY, 1.54056f, profile,
                                        "powder-groundtruth-xray-pv-lorentzian",
                                        "../../test/data/ground_truth/powder_xray_pv_lorentzian_pbso4.txt",
                                        kPowderGroundTruthAbsTol, kPowderGroundTruthRelTol);
}

void TestPowderGroundTruthXrayAnisotropic()
{
   using namespace ObjCryst;
   auto* profile = new ReflectionProfilePseudoVoigtAnisotropic(MakePbso4AnisotropicProfile());
   ComparePowderSimulationToGroundTruth(RAD_XRAY, 1.54056f, profile,
                                        "powder-groundtruth-xray-anisotropic",
                                        "../../test/data/ground_truth/powder_xray_anisotropic_pbso4.txt",
                                        kPowderGroundTruthAbsTol, kPowderGroundTruthRelTol);
}

void TestPowderGroundTruthNeutronPseudoVoigtGaussian()
{
   using namespace ObjCryst;
   auto* profile = new ReflectionProfilePseudoVoigt();
   profile->SetProfilePar(.03f * DEG2RAD * DEG2RAD, 0, 0, 0.0f, 0);
   ComparePowderSimulationToGroundTruth(RAD_NEUTRON, 1.54056f, profile,
                                        "powder-groundtruth-neutron-pv-gaussian",
                                        "../../test/data/ground_truth/powder_neutron_pv_gaussian_pbso4.txt",
                                        kPowderGroundTruthAbsTol, kPowderGroundTruthRelTol);
}

void TestPowderGroundTruthNeutronPseudoVoigtLorentzian()
{
   using namespace ObjCryst;
   auto* profile = new ReflectionProfilePseudoVoigt();
   profile->SetProfilePar(.03f * DEG2RAD * DEG2RAD, 0, 0, 1.0f, 0);
   ComparePowderSimulationToGroundTruth(RAD_NEUTRON, 1.54056f, profile,
                                        "powder-groundtruth-neutron-pv-lorentzian",
                                        "../../test/data/ground_truth/powder_neutron_pv_lorentzian_pbso4.txt",
                                        kPowderGroundTruthAbsTol, kPowderGroundTruthRelTol);
}

void TestPowderPatternProfileOwnership()
{
   using namespace ObjCryst;
   ObjCryst::ref<ReflectionProfile> oldProfile;
   auto replacement=make_ref<ReflectionProfilePseudoVoigt>();
   {
      PowderPatternDiffraction phase;
      oldProfile=&phase.GetProfile();
      Check(oldProfile->ref_count()==2,"The default profile must be owned by its phase");
      phase.SetProfile(oldProfile.get());
      Check(oldProfile->ref_count()==2,"Reinstalling a profile must not add another reference");
      bool rejected=false;
      try { phase.SetProfile(nullptr); } catch(const ObjCrystException&) { rejected=true; }
      Check(rejected && &phase.GetProfile()==oldProfile.get(),"A null profile must leave the phase unchanged");

      phase.SetProfile(replacement.get());
      Check(oldProfile->ref_count()==1 && replacement->ref_count()==2,
            "Replacement must release the old profile and retain the new one");
      Check(phase.GetSubObjRegistry().Find(oldProfile.get())<0
            && phase.GetSubObjRegistry().Find(replacement.get())>=0,
            "Only the installed profile must appear in the phase sub-object registry");
      const RefinableObjClock before=phase.GetClockMaster();
      oldProfile->GetPar("W").SetValue(.00002);
      Check(!(phase.GetClockMaster()>before),"A detached profile must not change its former phase clock");
      replacement->GetPar("W").SetValue(.00003);
      Check(phase.GetClockMaster()>before,"The installed profile must update the phase clock");
   }
   Check(replacement->ref_count()==1,"A retained profile must survive its phase");
   {
      PowderPatternDiffraction first;
      first.SetProfile(replacement.get());
      {
         PowderPatternDiffraction second;
         second.SetProfile(replacement.get());
         Check(replacement->ref_count()==3,"Two phases can share a profile");
      }
      const RefinableObjClock before=first.GetClockMaster();
      replacement->GetPar("W").SetValue(.00005);
      Check(replacement->ref_count()==2 && first.GetClockMaster()>before,
            "A shared profile must still work after the other phase was deleted");
   }
   replacement->GetPar("W").SetValue(.00004);
   CheckNearAbs(replacement->GetPar("W").GetValue(),.00004,1e-10,"Retained profile parameters must remain usable");
}

void TestSpaceGroupExplorerKeepsPhase()
{
   using namespace ObjCryst;
   bool rejected = false;
   try { SpaceGroupExplorer explorer(nullptr); } catch(const ObjCrystException&) { rejected = true; }
   Check(rejected, "SpaceGroupExplorer should reject a null phase");
   rejected = false;
   {
      PowderPatternDiffraction local;
      try { SpaceGroupExplorer explorer(&local); } catch(const ObjCrystException&) { rejected = true; }
   }
   Check(rejected, "SpaceGroupExplorer should reject a phase without owner");

   const auto pattern = make_ref<PowderPattern>();
   const auto crystal = MakePbso4Crystal();
   auto* phase = new PowderPatternDiffraction;
   phase->SetCrystal(*crystal);
   pattern->AddPowderPatternComponent(*phase);
   const std::string spaceGroup = crystal->GetSpaceGroup().GetName();
   const long nbObj = gRefinableObjRegistry.GetNb();
   {
      SpaceGroupExplorer explorer(phase);
      pattern->RemovePowderPatternComponent(*phase);
      Check(phase->ref_count() == 1 && phase->GetCrystal().GetName() == crystal->GetName(),
            "A removed phase should be kept alive by the SpaceGroupExplorer");
      rejected = false;
      try { explorer.Run("P1"); } catch(const ObjCrystException&) { rejected = true; }
      Check(rejected, "Exploring space groups for a removed phase should fail with an exception");
      Check(crystal->GetSpaceGroup().GetName() == spaceGroup, "A failed exploration should not change the crystal");
   }
   Check(gRefinableObjRegistry.GetNb() < nbObj, "The phase should be released with the SpaceGroupExplorer");
}

} // namespace

int main(int argc, char* argv[])
{
   if(argc != 2)
   {
      std::cerr << "Usage: api_powderpattern <test-case>" << std::endl;
      return 2;
   }

   const std::string testName = argv[1];

   if(testName == "powderpattern-background") TestPowderPatternBackground();
   else if(testName == "background-parameter-lifetime") TestBackgroundParameterLifetime();
   else if(testName == "powderpattern-background-hist") TestPowderPatternBackgroundHist();
   else if(testName == "powderpattern-background-hist-xml") TestPowderPatternBackgroundHistXML();
   else if(testName == "powderpattern-obs-initialized") TestPowderPatternObsInitialized();
   else if(testName == "powderpattern-diffraction") TestPowderPatternDiffraction();
   else if(testName == "powderpattern-scale-factor-integrated") TestPowderPatternScaleFactorIntegrated();
   else if(testName == "powderpattern-scale-factor-lifetime") TestPowderPatternScaleFactorLifetime();
   else if(testName == "powderpattern-component-ownership") TestPowderPatternComponentOwnership();
   else if(testName == "powderpattern-component-move") TestPowderPatternComponentMove();
   else if(testName == "powderpattern-component-copy") TestPowderPatternComponentCopy();
   else if(testName == "powderpattern-component-xml-reload") TestPowderPatternComponentXMLReload();
   else if(testName == "powderpattern-fit-scale-begin-optimization") TestPowderPatternFitScaleBeginOptimization();
   else if(testName == "powderpattern-fit-scale-excluded-regions") TestPowderPatternFitScaleExcludedRegionsMultiPhase();
   else if(testName == "powderpattern-diffraction-mur") TestPowderPatternDiffractionMuRAbsorption();
   else if(testName == "powderpattern-linear-polar-rate") TestPowderPatternLinearPolarRateRecalc();
   else if(testName == "powderpattern-texture-march-dollase") TestPowderPatternTextureMarchDollaseRecalc();
   else if(testName == "heap-backed-radiation-textures") TestHeapBackedRadiationAndTextures();
   else if(testName == "texture-march-dollase-delete-phase") TestTextureMarchDollaseDeletePhase();
   else if(testName == "powderpattern-profile-ownership") TestPowderPatternProfileOwnership();
   else if(testName == "reflectionprofile-cell-lifetime") TestReflectionProfileCellLifetime();
   else if(testName == "powderpattern-crystal-lifetime") TestPowderCrystalLifetime();
   else if(testName == "powderpattern-lebail-ownership-xml") TestPowderLeBailOwnershipAndXML();
   else if(testName == "spacegroup-explorer-keeps-phase") TestSpaceGroupExplorerKeepsPhase();
   else if(testName == "powderpattern-diffraction-lebail-fhklobs") TestPowderPatternDiffractionLeBailFhklObsSq();
   else if(testName == "powderpattern-diffraction-fhklobs-recalc") TestPowderPatternDiffractionSetFhklObsSqRecalc();
   else if(testName == "powderpattern-diffraction-fhklobs-invalid") TestPowderPatternDiffractionSetFhklObsSqInvalid();
   else if(testName == "powderpattern-diffraction-fhklobs-new-reflections") TestPowderPatternDiffractionFhklObsSqNewReflections();
   else if(testName == "powderpattern-diffraction-refl-profiles") TestPowderPatternDiffractionReflProfiles();
   else if(testName == "powderpattern-diffraction-intensity-corr-max-stol") TestPowderPatternDiffractionIntensityCorrMaxSinThetaOvLambda();
   else if(testName == "powderpattern-import") TestPowderPatternImport();
   else if(testName == "scatteringcorr-subclasses") TestScatteringCorrSubclasses();
   else if(testName == "reflectionprofile-pseudo-voigt") TestReflectionProfilePseudoVoigt();
   else if(testName == "reflectionprofile-pseudo-voigt-tch") TestReflectionProfilePseudoVoigtTCH();
   else if(testName == "reflectionprofile-double-exponential-pv") TestReflectionProfileDoubleExponentialPseudoVoigt();
   else if(testName == "reflectionprofile-pv-anisotropic-direct") TestReflectionProfilePseudoVoigtAnisotropicDirect();
   else if(testName == "powder-groundtruth-xray-pv-gaussian") TestPowderGroundTruthXrayPseudoVoigtGaussian();
   else if(testName == "powder-groundtruth-xray-pv-lorentzian") TestPowderGroundTruthXrayPseudoVoigtLorentzian();
   else if(testName == "powder-groundtruth-xray-anisotropic") TestPowderGroundTruthXrayAnisotropic();
   else if(testName == "powder-groundtruth-neutron-pv-gaussian") TestPowderGroundTruthNeutronPseudoVoigtGaussian();
   else if(testName == "powder-groundtruth-neutron-pv-lorentzian") TestPowderGroundTruthNeutronPseudoVoigtLorentzian();
   else
   {
      std::cerr << "Unknown test case: " << testName << std::endl;
      return 2;
   }

   return 0;
}
