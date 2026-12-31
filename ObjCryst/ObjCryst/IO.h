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

/** \brief The objects loaded from an XML or CIF file, see XMLCrystFileLoadOwnedObjects()
* and e.g. CreateOwnedCrystalsFromCIF().
*
* This keeps the loaded objects alive. A ref<> can also be used to keep one of them, but the
* diffraction data and the optimizers do not keep the objects they use alive.
*
* It also keeps the external objects which the loaded ones may use, see GetApprovedRoots().
*
* This can be moved but not copied. The optimizers are deleted first, and then the other
* objects from the last to the first, as an object only uses those which are before it. The
* external objects are released at the end.
*/
class [[nodiscard]] LoadedObjects
{
   public:
      /// \param approvedRoots: the external objects which the loaded ones may use, in an order
      /// where each object is after those it uses. Null references are ignored.
      explicit LoadedObjects(std::vector<ref<RefinableObj>> approvedRoots={});
      ~LoadedObjects();
      LoadedObjects(LoadedObjects &&) noexcept;
      LoadedObjects &operator=(LoadedObjects &&) noexcept;
      /// Add an object, after those it uses.
      void Add(ref<RefinableObj> obj);
      /// Add an optimizer. The objects it uses must already be there.
      void Add(std::unique_ptr<OptimizationObj> optimizer);
      /// The Crystal, PowderPattern and DiffractionDataSingleCrystal objects, in the order of the file
      const std::vector<ref<RefinableObj>> &GetRefinableRoots() const noexcept;
      /// The optimizers, in the order of the file
      const std::vector<std::unique_ptr<OptimizationObj>> &GetOptimizerRoots() const noexcept;
      /// The external objects which the loaded ones may use. They were not loaded.
      const std::vector<ref<RefinableObj>> &GetApprovedRoots() const noexcept;
      /// Take the optimizers. They must be deleted before the objects they use.
      std::vector<std::unique_ptr<OptimizationObj>> TakeOptimizerRoots() noexcept;

   private:
      std::vector<ref<RefinableObj>> mApprovedRoots;
      std::vector<ref<RefinableObj>> mRefinableRoots;
      std::vector<std::unique_ptr<OptimizationObj>> mOptimizerRoots;
};

/** \brief Load all 'top' objects (Crystal, PowderPattern, DiffractionDataSingleCrystal and
* GlobalOptimObj) from an XML file, as written by XMLCrystFileSaveGlobal().
*
* The objects belong to the result, and all are deleted if an exception is thrown. They are
* not listed in gTopRefinableObjRegistry nor in the registry of their class (e.g.
* gCrystalRegistry), so XMLCrystFileSaveGlobal() does not save them.
*
* An object which uses another one (e.g. the Crystal of a powder diffraction phase) can only
* use those which are before it in the file, or else in approvedRoots, and never others which
* already existed. If several have the same name, the last one is used. Other tags are ignored.
*
* An ObjCrystException is thrown if the file cannot be read, has no closing ObjCryst tag (e.g.
* it is truncated), or if an object needs another one which is not found.
*
* \param is: the input stream, read up to the closing ObjCryst tag. Its locale and its
* exception mask are modified.
* \param approvedRoots: the existing objects which can be used, see LoadedObjects::LoadedObjects().
*/
[[nodiscard]] LoadedObjects XMLCrystFileLoadOwnedObjects(
   std::istream &is, const std::vector<ref<RefinableObj>> &approvedRoots={});
/// Load all 'top' objects from an XML file, see the function above
[[nodiscard]] LoadedObjects XMLCrystFileLoadOwnedObjects(
   const string &filename, const std::vector<ref<RefinableObj>> &approvedRoots={});

namespace detail
{
/// True while XMLCrystFileLoadOwnedObjects() is used in this thread
bool IsLoadingXML() noexcept;
/** Find the object used by another one, for the XMLInput() functions.
*
* This looks only in the objects known by XMLCrystFileLoadOwnedObjects(), or in the
* global registries if it is not used. An ObjCrystException is thrown if there is no such object.
* \param name, type: the name and the class name of the object
*/
RefinableObj &FindXMLObject(const string &name, const string &type);
}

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

/** \brief Load all 'top' objects from a file (Crystal, PowderPattern, DiffDataSingleCrystal
*  and GlobalOptimObj objects). All objects are directly allocated, and can be accessed through
* their respective global registry (eg gCrystalRegistry fro a Crysta, etc...)
*
* These objects are never deleted automatically: use XMLCrystFileLoadOwnedObjects() in new code.
*
* \param file: the filename from which the objects will be loaded.
*/
void XMLCrystFileLoadAllObject(const string & file);
/// Load all 'top' objects from a stream, see XMLCrystFileLoadAllObject(const string&)
void XMLCrystFileLoadAllObject(std::istream &is);

}

#endif //_OBJCRYST_IOCRYST_H_
