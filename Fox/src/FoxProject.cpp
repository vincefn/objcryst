/*  Fox: Free Objects for Crystallography
    (c) 2000- Vincent Favre-Nicolin

    This program is free software; you can redistribute it and/or modify
    it under the terms of the GNU General Public License as published by
    the Free Software Foundation; either version 2 of the License, or
    (at your option) any later version.
*/
#include "FoxProject.h"

#include <istream>
#include <stdexcept>
#include <utility>

#include "ObjCryst/ObjCryst/CIF.h"
#include "ObjCryst/ObjCryst/Crystal.h"
#include "ObjCryst/ObjCryst/DiffractionDataSingleCrystal.h"
#include "ObjCryst/ObjCryst/PowderPattern.h"
#include "ObjCryst/ObjCryst/ProjectRootRegistration.h"
#include "ObjCryst/RefinableObj/GlobalOptimObj.h"

using namespace ObjCryst;

namespace
{
/// Call function(object, registry) with the actual type of a project root
template<class F> void VisitRoot(RefinableObj &root, F function)
{
   if(auto *crystal=dynamic_cast<Crystal*>(&root)) function(*crystal,gCrystalRegistry);
   else if(auto *pattern=dynamic_cast<PowderPattern*>(&root)) function(*pattern,gPowderPatternRegistry);
   else if(auto *single=dynamic_cast<DiffractionDataSingleCrystal*>(&root))
      function(*single,gDiffractionDataSingleCrystalRegistry);
   else throw std::invalid_argument("FoxProject: cannot own an object of class "+root.GetClassName());
}

struct Publish
{
   template<class T> void operator()(T &root, ObjRegistry<T> &registry) const
   {detail::RegisterProjectRoot(root,registry);}
};

struct Unpublish
{
   template<class T> void operator()(T &root, ObjRegistry<T> &registry) const
   {
      registry.DeRegister(root);
      gTopRefinableObjRegistry.DeRegister(root);
   }
};

/// Objects added to the registries, which are removed again unless Keep() is called
class Publication
{
   public:
      Publication(std::size_t nbRoot, std::size_t nbOptimizer)
      {
         mvRoot.reserve(nbRoot);
         mvOptimizer.reserve(nbOptimizer);
      }
      ~Publication()
      {
         for(auto *optimizer : mvOptimizer) gOptimizationObjRegistry.DeRegister(*optimizer);
         for(auto *root : mvRoot) VisitRoot(*root,Unpublish());
      }
      Publication(const Publication &) = delete;
      Publication &operator=(const Publication &) = delete;
      void Add(RefinableObj &root)
      {
         // An object made with a public constructor is already listed, and stays so on failure
         const bool listed = gTopRefinableObjRegistry.Find(&root)>=0;
         VisitRoot(root,Publish());
         if(!listed) mvRoot.push_back(&root);
      }
      void Add(OptimizationObj &optimizer)
      {
         gOptimizationObjRegistry.Register(optimizer);
         mvOptimizer.push_back(&optimizer);
      }
      void Keep() noexcept
      {
         mvRoot.clear();
         mvOptimizer.clear();
      }
   private:
      std::vector<RefinableObj*> mvRoot;
      std::vector<OptimizationObj*> mvOptimizer;
};
}

FoxProject::~FoxProject() {this->Clear();}

void FoxProject::Adopt(LoadedObjects &&loaded)
{
   for(const auto &root : loaded.GetApprovedRoots())
      if(root && !this->Owns(root.get()))
         throw std::invalid_argument("FoxProject: the loaded objects use "+root->GetClassName()+" "
                                     +root->GetName()+", which is not in the project");
   this->Commit(loaded.GetRefinableRoots(),loaded.TakeOptimizerRoots());
}

void FoxProject::Adopt(const ObjCryst::ref<RefinableObj> &root)
{
   if(!root) throw std::invalid_argument("FoxProject: cannot adopt an empty handle");
   if(!this->Owns(root.get())) this->Commit({root},{});
}

void FoxProject::Adopt(std::unique_ptr<OptimizationObj> optimizer)
{
   if(!optimizer) throw std::invalid_argument("FoxProject: cannot adopt an empty optimizer");
   std::vector<std::unique_ptr<OptimizationObj>> optimizers;
   optimizers.push_back(std::move(optimizer));
   this->Commit({},std::move(optimizers));
}

void FoxProject::Commit(const std::vector<ObjCryst::ref<RefinableObj>> &roots,
                        std::vector<std::unique_ptr<OptimizationObj>> optimizers)
{
   mvRefinableRoot.reserve(mvRefinableRoot.size()+roots.size());
   mvOptimizerRoot.reserve(mvOptimizerRoot.size()+optimizers.size());
   Publication publication(roots.size(),optimizers.size());
   for(const auto &root : roots) publication.Add(*root);
   for(const auto &optimizer : optimizers) publication.Add(*optimizer);

   // Nothing can fail from here
   for(const auto &root : roots) mvRefinableRoot.push_back(root);
   for(auto &optimizer : optimizers) mvOptimizerRoot.push_back(std::move(optimizer));
   publication.Keep();
}

void FoxProject::Replace(LoadedObjects &&loaded)
{
   FoxProject next;
   next.Adopt(std::move(loaded));// Throws if the new objects use the current ones
   mvRefinableRoot.swap(next.mvRefinableRoot);
   mvOptimizerRoot.swap(next.mvOptimizerRoot);
}

void FoxProject::Clear()
{
   // The project is empty before any object is destroyed
   std::vector<std::unique_ptr<OptimizationObj>> optimizers;
   std::vector<ObjCryst::ref<RefinableObj>> roots;
   optimizers.swap(mvOptimizerRoot);
   roots.swap(mvRefinableRoot);

   for(auto &optimizer : optimizers) gOptimizationObjRegistry.DeRegister(*optimizer);
   for(auto &root : roots) VisitRoot(*root,Unpublish());

   while(!optimizers.empty()) optimizers.pop_back();
   for(auto pos=roots.rbegin();pos!=roots.rend();++pos)
      if(dynamic_cast<Crystal*>(pos->get())==nullptr) pos->reset();
   while(!roots.empty()) roots.pop_back();
}

void FoxProject::LoadXML(std::istream &in)
{
   this->Adopt(XMLCrystFileLoadOwnedObjects(in,mvRefinableRoot));
   (*fpObjCrystInformUser)("Finished loading XML");
}

void FoxProject::LoadXML(const std::string &filename)
{
   this->Adopt(XMLCrystFileLoadOwnedObjects(filename,mvRefinableRoot));
   (*fpObjCrystInformUser)("Finished loading XML file:"+filename);
}

void FoxProject::LoadCIF(std::istream &in, bool verbose, bool connectAtoms, bool oneScatteringPowerPerElement)
{
   CIF cif(in,true,verbose);
   const auto crystals = CreateOwnedCrystalsFromCIF(cif,verbose,true,false,false,mvRefinableRoot);
   for(const auto &root : crystals.GetRefinableRoots())
   {
      auto &crystal = dynamic_cast<Crystal&>(*root);
      crystal.MergeEqualScatteringPowers(oneScatteringPowerPerElement);
      if(connectAtoms) crystal.ConnectAtoms();
      #ifdef __WX__CRYST__
      if(crystal.GetNbScatterer()>20)
         (*fpObjCrystInformUser)("CIF: the display of "+std::to_string(crystal.GetNbScatterer())
                                 +" independent scatterers could take a while...");
      #endif
   }
   const auto patterns = CreateOwnedPowderPatternsFromCIF(cif);
   // Single crystal data use the last Crystal, from this CIF if possible
   auto approved = mvRefinableRoot;
   approved.insert(approved.end(),crystals.GetRefinableRoots().begin(),crystals.GetRefinableRoots().end());
   const auto singles = CreateOwnedSingleCrystalDataFromCIF(cif,approved);

   std::vector<ObjCryst::ref<RefinableObj>> roots;
   for(const auto *loaded : {&crystals,&patterns,&singles})
      roots.insert(roots.end(),loaded->GetRefinableRoots().begin(),loaded->GetRefinableRoots().end());
   if(roots.empty()) throw std::runtime_error("No crystal structure or diffraction data in this CIF");
   this->Commit(roots,{});
}

const std::vector<ObjCryst::ref<RefinableObj>> &FoxProject::GetRefinableRoots() const noexcept {return mvRefinableRoot;}

std::size_t FoxProject::GetNbOptimizerRoots() const noexcept {return mvOptimizerRoot.size();}

bool FoxProject::Owns(const RefinableObj *root) const noexcept
{
   for(const auto &owned : mvRefinableRoot) if(owned==root) return true;
   return false;
}
