/*
 * Adapted from nanobind's intrusive/counter.inl
 * (Copyright (c) 2023 Wenzel Jakob, BSD license in IntrusiveRef.LICENSE).
 * Compile exactly once: included by RefinableObj.cpp so even legacy build
 * configurations need no separate translation unit.
 */
#include "ObjCryst/RefinableObj/IntrusiveRef.h"
#include <cstdio>
#include <cstdlib>
#include <limits>

namespace ObjCryst
{
namespace
{
void (*inc_ref_python)(PyObject*) = nullptr;
void (*dec_ref_python)(PyObject*) = nullptr;
// Callbacks are immutable once published. The atomic state avoids exposing
// a partially initialized pair (0: not installed; 1: installing; 2: ready).
std::atomic<unsigned> callbacks_state{0};

[[noreturn]] void counter_error(const char* explanation) noexcept
{
   std::fprintf(stderr,"ObjCryst intrusive counter: %s\n",explanation);
   std::abort();
}
}

void intrusive_init(void (*inc_ref_py)(PyObject*),
                    void (*dec_ref_py)(PyObject*)) noexcept
{
   if(!inc_ref_py || !dec_ref_py) counter_error("null Python callback");
   unsigned expected=0;
   if(!callbacks_state.compare_exchange_strong(expected,1))
   {
      // Reusing the exact same callbacks after publication is harmless;
      // replacing them or initializing concurrently is a programming error.
      if(expected==2 && inc_ref_python==inc_ref_py && dec_ref_python==dec_ref_py) return;
      counter_error("Python callbacks already installed or being installed");
   }
   inc_ref_python=inc_ref_py;
   dec_ref_python=dec_ref_py;
   callbacks_state.store(2);
}

void IntrusiveCounter::inc_ref() const noexcept
{
   auto state=mState.load();
   while(true)
   {
      if(state&1)
      {
         if(state>std::numeric_limits<std::uintptr_t>::max()-2)
            counter_error("reference count overflow");
         if(!mState.compare_exchange_weak(state,state+2)) continue;
      }
      else
      {
         if(!inc_ref_python) counter_error("Python callback not installed");
         inc_ref_python(reinterpret_cast<PyObject*>(state));
      }
      return;
   }
}

bool IntrusiveCounter::dec_ref() const noexcept
{
   auto state=mState.load();
   while(true)
   {
      if(state&1)
      {
         if(state==1) counter_error("reference count underflow");
         if(!mState.compare_exchange_weak(state,state-2)) continue;
         return state==3;
      }
      if(!dec_ref_python) counter_error("Python callback not installed");
      dec_ref_python(reinterpret_cast<PyObject*>(state));
      // The callback may have destroyed this object. Do not touch it again.
      return false;
   }
}

size_t IntrusiveCounter::ref_count() const noexcept
{
   const auto state=mState.load();
   return (state&1) ? static_cast<size_t>(state>>1) : 0;
}

PyObject* IntrusiveCounter::self_py() const noexcept
{
   const auto state=mState.load();
   return (state&1) ? nullptr : reinterpret_cast<PyObject*>(state);
}

void IntrusiveCounter::set_self_py(PyObject* self) noexcept
{
   const auto address=reinterpret_cast<std::uintptr_t>(self);
   if(!address || (address&1)) counter_error("invalid Python wrapper address");
   if(callbacks_state.load()!=2) counter_error("Python callbacks not installed");

   auto state=mState.load();
   std::uintptr_t transferred=0;
   // First create the required Python references, then atomically switch to
   // Python counting. Retry if native inc_ref/dec_ref changed the count
   // during the handoff; refund any surplus after publication. The wrapping
   // caller has its own live Python reference throughout the handoff.
   while(true)
   {
      if(!(state&1)) counter_error("Python wrapper already associated");
      const auto count=state>>1;
      while(transferred<count)
      {
         inc_ref_python(self);
         ++transferred;
      }
      if(mState.compare_exchange_weak(state,address))
      {
         while(transferred>count)
         {
            dec_ref_python(self);
            --transferred;
         }
         return;
      }
   }
}

} // namespace ObjCryst
