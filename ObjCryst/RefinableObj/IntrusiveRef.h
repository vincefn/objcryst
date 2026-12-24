/*
 * Intrusive reference counting, adapted from nanobind's intrusive/counter.h
 * and intrusive/ref.h by Wenzel Jakob (Copyright (c) 2023).
 * The original BSD license is reproduced in IntrusiveRef.LICENSE.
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

// Use the same opaque type as Python.h, without including Python.h.
extern "C" {
   struct _object;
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
      IntrusiveCounter() noexcept = default;
      IntrusiveCounter(const IntrusiveCounter&) noexcept {}
      IntrusiveCounter(IntrusiveCounter&&) noexcept {}
      IntrusiveCounter& operator=(const IntrusiveCounter&) noexcept { return *this; }
      IntrusiveCounter& operator=(IntrusiveCounter&&) noexcept { return *this; }

      void inc_ref() const noexcept;
      /// Returns true only for the last native reference; caller must delete.
      bool dec_ref() const noexcept;
      /// Native count only. Returns zero after transition to Python.
      size_t ref_count() const noexcept;
      /// Borrowed opaque pointer, null while native.
      PyObject* self_py() const noexcept;
      /// One-time transfer to a live Python wrapper.
      void set_self_py(PyObject* self) noexcept;

   private:
      // Odd: (native reference count << 1) | 1. Even: aligned PyObject*.
      mutable std::atomic<std::uintptr_t> mState{1};
};

/** Install the Python reference counting callbacks before wrapping objects.
 * Both callbacks must provide appropriate interpreter/GIL synchronization,
 * must not throw, and must remain valid for the lifetime of every associated
 * object. Initial installation must not be concurrent with another call to
 * intrusive_init() or with wrapping objects. Repeated calls with the same
 * callback pair after installation are harmless; replacement is rejected.
 */
void intrusive_init(void (*inc_ref_py)(PyObject*),
                    void (*dec_ref_py)(PyObject*)) noexcept;

/// Common lightweight, polymorphic base for intrusive objects.
class IntrusiveBase
{
   public:
      void inc_ref() const noexcept { mCounter.inc_ref(); }
      bool dec_ref() const noexcept { return mCounter.dec_ref(); }
      size_t ref_count() const noexcept { return mCounter.ref_count(); }
      PyObject* self_py() const noexcept { return mCounter.self_py(); }
      /// False for a stack or embedded object, which must never be stored in a ref.
      bool has_owner() const noexcept { return (this->ref_count()>0)||(this->self_py()!=nullptr); }
      void set_self_py(PyObject* self) noexcept { mCounter.set_self_py(self); }
      virtual ~IntrusiveBase() { assert(ref_count()==0); }

   private:
      mutable IntrusiveCounter mCounter;
};

inline void inc_ref(const IntrusiveBase* p) noexcept
{
   if(p) p->inc_ref();
}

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
      ref() noexcept = default;
      ref(std::nullptr_t) noexcept {}
      explicit ref(T* p) noexcept : mPtr(p) { retain(mPtr); }
      ref(const ref& other) noexcept : ref(other.mPtr) {}
      ref(ref&& other) noexcept : mPtr(std::exchange(other.mPtr,nullptr)) {}

      template<class U, typename std::enable_if<std::is_convertible<U*,T*>::value,int>::type = 0>
      ref(const ref<U>& other) noexcept : ref(other.mPtr) {}
      template<class U, typename std::enable_if<std::is_convertible<U*,T*>::value,int>::type = 0>
      ref(ref<U>&& other) noexcept : mPtr(std::exchange(other.mPtr,nullptr)) {}

      ~ref() { release(mPtr); }

      ref& operator=(const ref& other) noexcept { reset(other.mPtr); return *this; }
      ref& operator=(ref&& other) noexcept
      {
         if(this!=&other)
         {
            T* old=std::exchange(mPtr,std::exchange(other.mPtr,nullptr));
            release(old);
         }
         return *this;
      }

      template<class U, typename std::enable_if<std::is_convertible<U*,T*>::value,int>::type = 0>
      ref& operator=(const ref<U>& other) noexcept { reset(other.mPtr); return *this; }
      template<class U, typename std::enable_if<std::is_convertible<U*,T*>::value,int>::type = 0>
      ref& operator=(ref<U>&& other) noexcept
      {
         T* old=std::exchange(mPtr,std::exchange(other.mPtr,nullptr));
         release(old);
         return *this;
      }

      ref& operator=(T* p) noexcept { reset(p); return *this; }
      ref& operator=(std::nullptr_t) noexcept { reset(); return *this; }

      void reset(T* next=nullptr) noexcept
      {
         if(next==mPtr) return;
         retain(next);
         T* old=std::exchange(mPtr,next);
         release(old);
      }

      void swap(ref& other) noexcept { std::swap(mPtr,other.mPtr); }

      T* get() const noexcept { return mPtr; }
      T* operator->() const noexcept { return mPtr; }
      T& operator*() const noexcept { return *mPtr; }
      explicit operator bool() const noexcept { return mPtr!=nullptr; }
      bool operator==(const ref& other) const noexcept { return mPtr==other.mPtr; }
      bool operator!=(const ref& other) const noexcept { return mPtr!=other.mPtr; }
      bool operator==(const T* p) const noexcept { return mPtr==p; }
      bool operator!=(const T* p) const noexcept { return mPtr!=p; }
      friend bool operator==(const T* p,const ref& other) noexcept { return other==p; }
      friend bool operator!=(const T* p,const ref& other) noexcept { return other!=p; }

   private:
      // A real C++ conversion adjusts the pointer even for virtual inheritance.
      // Never reinterpret_cast an object/virtual-base address when refcounting.
      static void retain(T* p) noexcept { ObjCryst::inc_ref(static_cast<const IntrusiveBase*>(p)); }
      static void release(T* p) noexcept { ObjCryst::dec_ref(static_cast<const IntrusiveBase*>(p)); }
      T* mPtr=nullptr;
};

template<class T,class... Args> ref<T> make_ref(Args&&... args)
{
   return ref<T>(new T(std::forward<Args>(args)...));
}

} // namespace ObjCryst
#endif
