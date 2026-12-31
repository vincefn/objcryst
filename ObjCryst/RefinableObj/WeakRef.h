/*  ObjCryst++ Object-Oriented Crystallographic Library
    (c) 2026- Vincent Favre-Nicolin vincefn@gmail.com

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
    Foundation, Inc., 51 Franklin Street, Fifth Floor, Boston, MA  02110-1301  USA
*/
#ifndef _OBJCRYST_WEAKREF_H_
#define _OBJCRYST_WEAKREF_H_

#include <memory>

namespace ObjCryst
{
class RefinableObj;

/** Throw the exception for a weak_ref without object, e.g. "This PowderPatternDiffraction:NaCl
 * needs its PowderPattern, which was deleted or never set".
 *
 * \param holder: the object which has the weak_ref as a member, or a null pointer if not known
 * \param target: what the weak_ref refers to, e.g. "PowderPattern"
 */
[[noreturn]] void ThrowNullWeakRef(const RefinableObj *holder,const char *target);

/** Member of an object which can be the target of weak references, see weak_ref.
 *
 * It lets the weak references know when the object is deleted. It must be a member of the
 * object itself, which normally has a function returning a weak_ref, e.g. Crystal::GetWeakRef().
 */
class WeakRefSource
{
   public:
      /// Create a source, for an object which nothing refers to yet.
      WeakRefSource():mpToken(std::make_shared<const int>(0)){}
      /// The copy of an object is another object: existing weak references are not copied.
      WeakRefSource(const WeakRefSource&):WeakRefSource(){}
      /// The object stays the same when it is assigned: its weak references are unchanged.
      WeakRefSource& operator=(const WeakRefSource&) noexcept {return *this;}
      /** Make all weak references to the object null. This is automatic when the source is deleted,
       * but should be called in the destructor of the object, before anything else is deleted.
       */
      void Expire() noexcept {mpToken.reset();}
      /// Used by weak_ref: what expires when the object is deleted. It does not keep the object alive.
      std::weak_ptr<const int> GetToken() const noexcept {return mpToken;}
   private:
      /// Only its existence matters, not its value. Null after Expire().
      std::shared_ptr<const int> mpToken;
};

/** Reference to an object which does not keep it alive, and becomes null when it is deleted.
 *
 * This is used by the parts of an object to access their parent, e.g. by a Scatterer for its
 * Crystal: the parent owns its parts with ref<T>, and the parts never own their parent.
 *
 * This does not use the intrusive reference counter: it also works for objects which are not
 * managed by ref<T>, e.g. a Crystal created on the stack.
 *
 * The holder is only used for the message of the exceptions. It is not copied with the reference.
 */
template<class T> class weak_ref
{
   public:
      /// Null reference
      weak_ref() noexcept = default;
      /** Null reference, which is a member of another object
       *
       * \param holder: the object which has this reference as a member
       * \param target: what this will refer to, e.g. "PowderPattern". Must be a string literal.
       */
      weak_ref(const RefinableObj &holder,const char *target) noexcept:mpHolder(&holder),mpTarget(target){}
      /// Reference to the same object. The holder is not copied.
      weak_ref(const weak_ref &old) noexcept:mpObj(old.mpObj),mToken(old.mToken){}
      /// Refer to the same object. The holder does not change.
      weak_ref& operator=(const weak_ref &rhs) noexcept {mpObj=rhs.mpObj;mToken=rhs.mToken;return *this;}
      /** Reference to an object
       *
       * \param obj: the object
       * \param source: the WeakRefSource which is a member of this object
       */
      weak_ref(T &obj,const WeakRefSource &source) noexcept:mpObj(&obj),mToken(source.GetToken()){}
      /** The object, or a null pointer if it was deleted.
       *
       * The pointer should be used immediately and not stored, as it does not keep the object alive.
       */
      T* get() const noexcept {return mToken.expired() ? nullptr : mpObj;}
      /** The object
       *
       * \throws ObjCrystException if there is none, or if it was deleted.
       */
      T& operator*() const
      {
         T *p=this->get();
         if(p==nullptr) ThrowNullWeakRef(mpHolder,mpTarget);
         return *p;
      }
      /// Access the members of the object, with the same check as operator*().
      T* operator->() const {return &**this;}
      /// True if this is a reference to an object which was deleted. False for a null reference.
      bool expired() const noexcept {return mpObj!=nullptr && mToken.expired();}
      /// True if the object still exists
      explicit operator bool() const noexcept {return this->get()!=nullptr;}
      /// Forget the object
      void reset() noexcept {mpObj=nullptr;mToken.reset();}
   private:
      /// The object. Only valid as long as mToken has not expired.
      T *mpObj=nullptr;
      /// Expires when the object is deleted
      std::weak_ptr<const int> mToken;
      /// The object which has this reference as a member, or a null pointer. For exceptions.
      const RefinableObj *mpHolder=nullptr;
      /// What this refers to. For exceptions.
      const char *mpTarget="object";
};

} // namespace ObjCryst
#endif
