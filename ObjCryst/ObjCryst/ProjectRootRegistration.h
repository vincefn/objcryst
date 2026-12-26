#ifndef OBJCRYST_PROJECT_ROOT_REGISTRATION_H
#define OBJCRYST_PROJECT_ROOT_REGISTRATION_H

#include "ObjCryst/RefinableObj/RefinableObj.h"

namespace ObjCryst
{
namespace detail
{
   // Use default initialization without publishing a project root.
   struct StagedRoot {};

   template<class T> void RegisterProjectRoot(T &root, ObjRegistry<T> &registry)
   {
      registry.Register(root);
      try
      {
         gTopRefinableObjRegistry.Register(root);
      }
      catch(...)
      {
         registry.DeRegister(root);
         throw;
      }
   }
}
}

#endif
