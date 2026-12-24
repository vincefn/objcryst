/*  ObjCryst++ Object-Oriented Crystallographic Library
    (c) 2000-2002 Vincent Favre-Nicolin vincefn@users.sourceforge.net
        2000-2001 University of Geneva (Switzerland)

    This program is free software; you can redistribute it and/or modify
    it under the terms of the GNU General Public License as published by
    the Free Software Foundation; either version 2 of the License, or
    (at your option) any later version.

    This program is distributed in the hope that it will be useful,
    but WITHOUT ANY WARRANTY; without even the implied warranty of
    MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
    GNU General Public License for more details.

    You should have received a copy of the GNU General Public License
    along with this program; if not, write to the Free Software
    Foundation, Inc., 59 Temple Place, Suite 330, Boston, MA  02111-1307  USA
*/
/*   IO.h
*
*/
#ifndef _OBJCRYST_IOCRYST_H_
#define _OBJCRYST_IOCRYST_H_

#include <memory>
#include "ObjCryst/RefinableObj/IO.h"
#include "ObjCryst/RefinableObj/RefinableObj.h"


namespace ObjCryst
{
class OptimizationObj;
class CIF;

/** Owns the roots of a single XML document or CIF and retains any approved external
*   roots. Keep the result alive while using the loaded objects or copies of
*   their handles, since they can still borrow these dependencies. Loaded
*   root accessors preserve file order and report only newly loaded objects.
*   The result releases optimizers first, then models in reverse file order,
*   then external roots in reverse approval order.
*/
class [[nodiscard]] LoadedObjects
{
   public:
      LoadedObjects();
      ~LoadedObjects();
      LoadedObjects(LoadedObjects &&) noexcept;
      LoadedObjects &operator=(LoadedObjects &&) noexcept;
      LoadedObjects(const LoadedObjects &) = delete;
      LoadedObjects &operator=(const LoadedObjects &) = delete;

      const std::vector<ref<RefinableObj>> &GetRefinableRoots() const noexcept;
      std::size_t GetNbOptimizerRoots() const noexcept;
      OptimizationObj &GetOptimizerRoot(std::size_t index) const;
      /// External objects which the loaded ones may use
      const std::vector<ref<RefinableObj>> &GetApprovedRoots() const noexcept;
      /// Transfer the optimizers. They must be destroyed before the objects they use.
      std::vector<std::unique_ptr<OptimizationObj>> TakeOptimizerRoots() noexcept;

   private:
      std::vector<ref<RefinableObj>> mApprovedRoots;
      std::vector<ref<RefinableObj>> mRefinableRoots;
      std::vector<std::unique_ptr<OptimizationObj>> mOptimizerRoots;
      friend LoadedObjects XMLCrystFileLoadOwnedObjects(
         std::istream &is, const std::vector<ref<RefinableObj>> &approvedRoots);
      friend LoadedObjects CreateOwnedPowderPatternsFromCIF(CIF &cif);
      friend LoadedObjects CreateOwnedSingleCrystalDataFromCIF(
         CIF &cif, const std::vector<ref<RefinableObj>> &approvedRoots);
      friend LoadedObjects CreateOwnedCrystalsFromCIF(
         CIF &cif, const bool verbose, const bool checkSymAsXYZ,
         const bool oneScatteringPowerPerElement, const bool connectAtoms,
         const std::vector<ref<RefinableObj>> &approvedRoots);
};

/** Load the roots of one ObjCryst document in dependency order. The stream
*   must contain the opening ObjCryst tag, its roots, and the closing tag,
*   with optional surrounding whitespace.
*   References resolve only to earlier roots in the document. If several have the
*   same class and name, the last one is used, since Fox can write such files. The staged roots
*   are absent from the typed root registries and gTopRefinableObjRegistry.
*   Project lookup and global XML saving require explicit publication by a
*   caller. General lifetime observers such as gRefinableObjRegistry may still
*   see the live roots.
*/
[[nodiscard]] LoadedObjects XMLCrystFileLoadOwnedObjects(std::istream &is);
[[nodiscard]] LoadedObjects XMLCrystFileLoadOwnedObjects(const string &filename);

/** Also allow references to the caller's approved external roots. Matching
*   uses exact class and name. An earlier document root takes precedence.
*   Otherwise a reference must match exactly one approved object identity.
*   Supply owning handles in dependency order. Keep any dependencies of
*   those external roots that are omitted from the list alive independently.
*   Empty handles are ignored.
*/
[[nodiscard]] LoadedObjects XMLCrystFileLoadOwnedObjects(
   std::istream &is, const std::vector<ref<RefinableObj>> &approvedRoots);
[[nodiscard]] LoadedObjects XMLCrystFileLoadOwnedObjects(
   const string &filename, const std::vector<ref<RefinableObj>> &approvedRoots);

/** \brief Save all Objcryst++ objects.
*
* This saves all Crystal, PowderPattern, DiffDataSingleCrystal and GlobalOptimObj objects,
* using the global registries for these classes. All other objects (Scatterer,
* ScatteringPower, PowderPatternComponent are saved as well since they are sub-objects
* of Crystal or PowderPattern objects).
*
* Saving is done in well-formed xml format.
*/
void XMLCrystFileSaveGlobal(const string & filename);
/** \brief Save all Objcryst++ objects.
*
* This saves all Crystal, PowderPattern, DiffDataSingleCrystal and GlobalOptimObj objects,
* using the global registries for these classes. All other objects (Scatterer,
* ScatteringPower, PowderPatternComponent are saved as well since they are sub-objects
* of Crystal or PowderPattern objects).
*
* Saving is done in well-formed xml format.
*/
void XMLCrystFileSaveGlobal(std::ostream &out);
/** \brief Get the list (tags) of ObjCryst objects in a file
*
* This will recognize only certain tags in the file (Crystal,PowderPattern,
* DiffDataSingleCrystal, GlobalOptimObj). Eventually it should include also
* the ZScatterer objects.
*
* \note It will be the duty of the caller to destroy all the tags which have been
* allocated.
*
* NOT TESTED YET !
*/
ObjRegistry<XMLCrystTag> XMLCrystFileLoadObjectList(const string & filename);

/** \brief Load an object from a file, identifying it from its tag
*
* \param file: the filename from which the object will be loaded.
* \param tagName: the name of the tag
* \param name: the name of the object to be found (in a 'Name' attribute)
* \param obj: the pointer to the object to be loaded. The allocation will be done
* by the function, and the pointer changed accordingly.
*
* NOT TESTED YET !
*/
template<class T> void XMLCrystFileLoadObject(const string & file,
                                              const string &tagName,
                                              const string &name, T*obj);

/// Transitional allocating loader for legacy Fox and Python callers that manage
/// raw roots through the global registries. New code should use the owned loader.
void XMLCrystFileLoadAllObject(const string & file);
/// Stream overload of the transitional raw-root loader.
void XMLCrystFileLoadAllObject(std::istream &is);

}

#endif //_OBJCRYST_IOCRYST_H_
