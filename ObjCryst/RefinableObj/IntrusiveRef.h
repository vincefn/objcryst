/** \file IntrusiveRef.h
 * Intrusive reference counting, adapted from nanobind's intrusive/counter.h
 * and intrusive/ref.h by Wenzel Jakob (Copyright (c) 2023).
 * See IntrusiveRef.LICENSE for the changes and the original BSD license.
 *
 * The C++ library has no Python or nanobind dependency. The optional
 * Python binding installs two callbacks and provides an opaque PyObject.
 */
#ifndef OBJCRYST_INTRUSIVE_REF_H
#define OBJCRYST_INTRUSIVE_REF_H

#include <atomic>
#include <cassert>
#include <cstddef>
#include <cstdint>
#include <type_traits>
#include <utility>

extern "C" {
   struct _object;
   /// Opaque Python object: the same type as in Python.h, which is not included here.
   typedef struct _object PyObject;
}

namespace ObjCryst
{
/** A single intrusive counter, initially native with zero references.
 *
 * Once a Python wrapper is associated with an object, every outstanding
 * native reference is transferred to that wrapper. All future operations
 * affect its Python reference count. There is never a second independent
 * lifetime counter. Copying an object starts a fresh, unassociated counter;
 * assignment does not alter the counter of the receiving object.
 *
 * Atomic reference counting does not make access to the object itself
 * thread-safe. A caller must already hold a valid reference (or otherwise
 * guarantee the object's lifetime) when acquiring a new reference.
 */
class IntrusiveCounter
{
   public:
      /// Start with no reference and no Python wrapper.
      IntrusiveCounter() noexcept = default;
      /// The references belong to the copied object: start with no reference.
      IntrusiveCounter(const IntrusiveCounter&) noexcept {}
      /// The references belong to the moved object: start with no reference.
      IntrusiveCounter(IntrusiveCounter&&) noexcept {}
      /// Does nothing: the references to this object do not change.
      IntrusiveCounter& operator=(const IntrusiveCounter&) noexcept { return *this; }
      /// Does nothing: the references to this object do not change.
      IntrusiveCounter& operator=(IntrusiveCounter&&) noexcept { return *this; }

      /// Add one reference, to the Python wrapper if there is one.
      void inc_ref() const noexcept;
      /** Remove one reference, from the Python wrapper if there is one.
       *
       * This aborts the program if there is no native reference to remove.
       *
       * \return true if this was the last native reference: the caller must then
       * delete the object. Always false with a Python wrapper, since Python then
       * deletes the object. The object may already be deleted in that case.
       */
      bool dec_ref() const noexcept;
      /// Number of native references. This is zero once there is a Python wrapper.
      size_t ref_count() const noexcept;
      /// The Python wrapper, or null if there is none. This does not add a reference.
      PyObject* self_py() const noexcept;
      /** Associate the Python wrapper, and transfer all native references to it.
       *
       * This can be done only once, after intrusive_init(). Any error aborts the program.
       *
       * \param self the wrapper, on which the caller must hold a reference.
       */
      void set_self_py(PyObject* self) noexcept;

   private:
      /// Odd: (native reference count << 1) | 1. Even: aligned PyObject*.
      mutable std::atomic<std::uintptr_t> mState{1};
};

/** Install the Python reference counting callbacks before wrapping objects.
 * Both callbacks must provide appropriate interpreter/GIL synchronization,
 * must not throw, and must remain valid for the lifetime of every associated
 * object. Initial installation must not be concurrent with another call to
 * intrusive_init() or with wrapping objects. Repeated calls with the same
 * callback pair after installation are harmless; replacement is rejected.
 *
 * \param inc_ref_py adds one reference to a Python object.
 * \param dec_ref_py removes one reference from a Python object, which can delete it.
 */
void intrusive_init(void (*inc_ref_py)(PyObject*),
                    void (*dec_ref_py)(PyObject*)) noexcept;

/** Common lightweight, polymorphic base for intrusive objects.
 *
 * Use ref<T> rather than calling inc_ref() and dec_ref() directly.
 */
class IntrusiveBase
{
   public:
      /// Add one reference, see IntrusiveCounter::inc_ref().
      void inc_ref() const noexcept { mCounter.inc_ref(); }
      /// Remove one reference. If this returns true the caller must delete the object,
      /// see IntrusiveCounter::dec_ref().
      bool dec_ref() const noexcept { return mCounter.dec_ref(); }
      /// Number of native references, zero once there is a Python wrapper.
      size_t ref_count() const noexcept { return mCounter.ref_count(); }
      /// The Python wrapper, or null if there is none. This does not add a reference.
      PyObject* self_py() const noexcept { return mCounter.self_py(); }
      /// False for a stack or embedded object, which must never be stored in a ref.
      bool has_owner() const noexcept { return (this->ref_count()>0)||(this->self_py()!=nullptr); }
      /// Associate the Python wrapper. Only for the Python bindings,
      /// see IntrusiveCounter::set_self_py().
      void set_self_py(PyObject* self) noexcept { mCounter.set_self_py(self); }
      /// There must be no native reference left, which is checked in debug mode.
      virtual ~IntrusiveBase() { assert(ref_count()==0); }

   private:
      /// The only reference counter of this object, for C++ and Python.
      mutable IntrusiveCounter mCounter;
};

/// Add one reference to an object, if the pointer is not null.
inline void inc_ref(const IntrusiveBase* p) noexcept
{
   if(p) p->inc_ref();
}

/// Remove one reference from an object, if the pointer is not null. The object is
/// deleted if this was the last reference.
inline void dec_ref(const IntrusiveBase* p) noexcept
{
   if(p && p->dec_ref()) delete p;
}

/** Owning intrusive reference to a heap object derived from IntrusiveBase.
 *
 * Construction from a raw pointer retains it (there is no adopt convention).
 * Copying retains, moving transfers. A native object is deleted on release
 * of its last reference. A Python-associated object is released by Python
 * instead, including those constructed in Python's own allocation.
 *
 * Never store the address of a stack or embedded object in ref<T>, and
 * never delete a referenced or Python-associated object manually. Raw
 * pointers/references obtained through get(), * and -> are borrowed.
 */
template<class T> class ref
{
   template<class U> friend class ref;

   public:
      /// Null reference.
      ref() noexcept = default;
      /// Null reference.
      ref(std::nullptr_t) noexcept {}
      /// Reference to an object on the heap, or a null reference.
      explicit ref(T* p) noexcept : mPtr(p) { retain(mPtr); }
      /// Add a reference to the same object.
      ref(const ref& other) noexcept : ref(other.mPtr) {}
      /// Take the reference of another ref, which becomes null.
      ref(ref&& other) noexcept : mPtr(std::exchange(other.mPtr,nullptr)) {}

      /// Add a reference to the same object, from a ref to a derived class.
      template<class U, typename std::enable_if<std::is_convertible<U*,T*>::value,int>::type = 0>
      ref(const ref<U>& other) noexcept : ref(other.mPtr) {}
      /// Take the reference of a ref to a derived class, which becomes null.
      template<class U, typename std::enable_if<std::is_convertible<U*,T*>::value,int>::type = 0>
      ref(ref<U>&& other) noexcept : mPtr(std::exchange(other.mPtr,nullptr)) {}

      /// Release the reference, which deletes the object if this was the last one.
      ~ref() { release(mPtr); }

      /// Refer to the same object as another ref, and release the previous one.
      ref& operator=(const ref& other) noexcept { reset(other.mPtr); return *this; }
      /// Take the reference of another ref, which becomes null, and release the previous one.
      ref& operator=(ref&& other) noexcept
      {
         if(this!=&other)
         {
            T* old=std::exchange(mPtr,std::exchange(other.mPtr,nullptr));
            release(old);
         }
         return *this;
      }

      /// Refer to the same object as a ref to a derived class, and release the previous one.
      template<class U, typename std::enable_if<std::is_convertible<U*,T*>::value,int>::type = 0>
      ref& operator=(const ref<U>& other) noexcept { reset(other.mPtr); return *this; }
      /// Take the reference of a ref to a derived class, which becomes null, and
      /// release the previous one.
      template<class U, typename std::enable_if<std::is_convertible<U*,T*>::value,int>::type = 0>
      ref& operator=(ref<U>&& other) noexcept
      {
         T* old=std::exchange(mPtr,std::exchange(other.mPtr,nullptr));
         release(old);
         return *this;
      }

      /// Same as reset(p).
      ref& operator=(T* p) noexcept { reset(p); return *this; }
      /// Same as reset().
      ref& operator=(std::nullptr_t) noexcept { reset(); return *this; }

      /** Refer to another object, and release the previous one.
       *
       * \param next the new object, which must be on the heap, or null.
       */
      void reset(T* next=nullptr) noexcept
      {
         if(next==mPtr) return;
         retain(next);
         T* old=std::exchange(mPtr,next);
         release(old);
      }

      /// Exchange the objects of two ref, without changing their counters.
      void swap(ref& other) noexcept { std::swap(mPtr,other.mPtr); }

      /// Borrowed pointer to the object, or null.
      T* get() const noexcept { return mPtr; }
      /// Access the object, which must not be null.
      T* operator->() const noexcept { return mPtr; }
      /// Access the object, which must not be null.
      T& operator*() const noexcept { return *mPtr; }
      /// True if this refers to an object.
      explicit operator bool() const noexcept { return mPtr!=nullptr; }
      /// True if both refer to the same object, or are null.
      bool operator==(const ref& other) const noexcept { return mPtr==other.mPtr; }
      /// True if they refer to different objects.
      bool operator!=(const ref& other) const noexcept { return mPtr!=other.mPtr; }
      /// True if this refers to this object.
      bool operator==(const T* p) const noexcept { return mPtr==p; }
      /// True if this does not refer to this object.
      bool operator!=(const T* p) const noexcept { return mPtr!=p; }
      /// True if the ref refers to this object.
      friend bool operator==(const T* p,const ref& other) noexcept { return other==p; }
      /// True if the ref does not refer to this object.
      friend bool operator!=(const T* p,const ref& other) noexcept { return other!=p; }

   private:
      // A real C++ conversion adjusts the pointer even for virtual inheritance.
      // Never reinterpret_cast an object/virtual-base address when refcounting.
      /// Add one reference to an object, or do nothing if it is null.
      static void retain(T* p) noexcept { ObjCryst::inc_ref(static_cast<const IntrusiveBase*>(p)); }
      /// Remove one reference from an object, or do nothing if it is null.
      static void release(T* p) noexcept { ObjCryst::dec_ref(static_cast<const IntrusiveBase*>(p)); }
      /// The object, or null.
      T* mPtr=nullptr;
};

/** Create an object on the heap, with a first reference.
 *
 * \param args the arguments of the constructor of T.
 * \return the reference which owns the new object.
 */
template<class T,class... Args> ref<T> make_ref(Args&&... args)
{
   return ref<T>(new T(std::forward<Args>(args)...));
}

} // namespace ObjCryst
#endif
