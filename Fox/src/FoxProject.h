/*  Fox: Free Objects for Crystallography
    (c) 2000- Vincent Favre-Nicolin

    This program is free software; you can redistribute it and/or modify
    it under the terms of the GNU General Public License as published by
    the Free Software Foundation; either version 2 of the License, or
    (at your option) any later version.
*/
#ifndef _FOX_PROJECT_H_
#define _FOX_PROJECT_H_

#include <iosfwd>
#include <memory>
#include <string>
#include <vector>

#include "ObjCryst/ObjCryst/IO.h"
#include "ObjCryst/RefinableObj/GlobalOptimObj.h"

/** Owner of the crystals, diffraction data and optimizers which are open in Fox.
*
* The global registries only list the objects. An object belongs to the project only after
* Adopt(), which also adds it to the registries: creating an object elsewhere never does.
*
* All the functions which add objects leave the project unchanged if they throw an exception.
* The project must be destroyed before the global registries, so it cannot be a static object.
*/
class FoxProject
{
   public:
      FoxProject() = default;
      ~FoxProject();
      FoxProject(const FoxProject &) = delete;
      FoxProject &operator=(const FoxProject &) = delete;

      /** Add all the objects from an XML file or a CIF. Any existing object that they use must
      * already be in the project, otherwise the project could not be saved.
      */
      void Adopt(ObjCryst::LoadedObjects &&loaded);
      /** Add a single Crystal, PowderPattern or DiffractionDataSingleCrystal. This does nothing if it
      * is already in the project. The Crystal used by diffraction data must be adopted first.
      */
      void Adopt(const ObjCryst::ref<ObjCryst::RefinableObj> &root);
      /// Add an optimizer. It must only optimize objects of the project.
      void Adopt(std::unique_ptr<ObjCryst::OptimizationObj> optimizer);
      /// Replace the whole project by new objects, which cannot use those of the current one.
      void Replace(ObjCryst::LoadedObjects &&loaded);
      /** Remove all objects from the project and the registries: optimizers, then diffraction data, then
      * crystals. An object which is also owned elsewhere survives, but diffraction data still only
      * borrow their Crystal, so an external owner must keep both.
      */
      void Clear();

      /** Load all the objects of an XML file. References use the objects of the file, then those
      * already in the project.
      */
      void LoadXML(std::istream &in);
      void LoadXML(const std::string &filename);
      /** Load the crystal structures, powder patterns and single crystal data of a CIF.
      * An exception is thrown if there are none.
      */
      void LoadCIF(std::istream &in, bool verbose=true, bool connectAtoms=true,
                   bool oneScatteringPowerPerElement=true);

      /// Crystals and diffraction data, in the order in which they were adopted
      const std::vector<ObjCryst::ref<ObjCryst::RefinableObj>> &GetRefinableRoots() const noexcept;
      std::size_t GetNbOptimizerRoots() const noexcept;

   private:
      /// Add new objects to the registries and to the project, or do nothing if this fails
      void Commit(const std::vector<ObjCryst::ref<ObjCryst::RefinableObj>> &roots,
                  std::vector<std::unique_ptr<ObjCryst::OptimizationObj>> optimizers);
      bool Owns(const ObjCryst::RefinableObj *root) const noexcept;
      std::vector<ObjCryst::ref<ObjCryst::RefinableObj>> mvRefinableRoot;
      std::vector<std::unique_ptr<ObjCryst::OptimizationObj>> mvOptimizerRoot;
};

#endif
