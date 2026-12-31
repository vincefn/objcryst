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
#ifndef _OBJCRYST_SCATTERING_CORR_H_
#define _OBJCRYST_SCATTERING_CORR_H_

#include "ObjCryst/ObjCryst/ScatteringData.h"

namespace ObjCryst
{

/** Base class to compute all kind of corrections to intensities:  Lorentz, Polar,
* absorption, texcture, extinction, etc...
*
* The computed intensities are to be multiplied by all the ScatteringCorr calculated.
*
*
* This is an abstract base class.
*/
class ScatteringCorr
{
   public:
      /// Constructor, with the associated ScatteringData object.
      ScatteringCorr(const ScatteringData & data);
      virtual ~ScatteringCorr();
      /// Get the name of this object
      virtual const string & GetName() const=0;
      /// Get the name of the class
      virtual const string & GetClassName() const=0;
      /// Get the vector of corrections for all reflections. Calculated values must
      /// be multiplied by these values.
      /// If the vector is empty (size==0), then no correction should be applied
      const CrystVector_REAL& GetCorr() const;
      /// Get the value of the clock corresponding to the last time the correction
      /// was actually computed
      const RefinableObjClock& GetClockCorr()const;
   protected:
      /// Do the computation of corrected intensities
      virtual void CalcCorr() const=0;
      /// The associated ScatteringData object, or null if it was deleted (see DetachData()).
      /// Use RequireData() to access it safely.
      const ScatteringData *mpData;
      /** The associated ScatteringData object.
      *
      * \throws ObjCrystException if it was deleted.
      */
      const ScatteringData& RequireData() const;
   private:
      friend class PowderPatternDiffraction;
      /** Forget the associated ScatteringData object. This is called when it is deleted,
      * since another reference can keep this correction alive.
      */
      void DetachData() noexcept { mpData=nullptr; }
   protected:
      /// The vector of correction to intensities.
      mutable CrystVector_REAL mCorr;
      /// The clock marking the last time the correction was calculated
      mutable RefinableObjClock mClockCorrCalc;
};

/** Lorentz Correction
*
* So far, it only considers the correction for equatorial diffraction:
* \f$ L = \frac{1}{\sin(2\theta)} \f$
*/
class LorentzCorr:public ScatteringCorr
{
   public:
      LorentzCorr(const ScatteringData & data);
      virtual ~LorentzCorr();
      virtual const string & GetName() const;
      virtual const string & GetClassName() const;
   protected:
      virtual void CalcCorr() const;
};

/** Polarization Correction
*
* So far, it only considers the correction for equatorial diffraction:
*\f$ P = \frac{1}{1+A}\left(1+A\cos^2(2\theta)\right) \f$ (Polarization factor), with
* \f$ A = \frac{1-f}{1+f} \f$, where f is the polarization rate of the incident
*beam in the plane which (i) includes the incident beam, and (ii) is perpendicular to
*the diffracting plane. For an X-Ray Tube without monochromator, A=1, and
*if there is a monochromator : \f$ A = \cos^2(2\theta_{mono}) \f$
*
* Currently, the linear polarization factor is directly read from the radiation object,
* and the linear polarization (if any) is assumed to be perpendicular to the diffracting
* plane (standard synchrotron geometry).
*
* \todo: extend this to take into account other diffracting & monochromatic geometries.
*/
class PolarizationCorr:public ScatteringCorr
{
   public:
      PolarizationCorr(const ScatteringData & data);
      virtual ~PolarizationCorr();
      virtual const string & GetName() const;
      virtual const string & GetClassName() const;
   protected:
      virtual void CalcCorr() const;
      mutable REAL mPolarAfactor;
};

/** Slit aperture correction (for powder)
*
* This correction takes into account the fact that diffraction
* rings (cones) have a portion of the ring proportionnal to
* \f$ SlitAp = \frac{1}{\sin(\theta)} \f$ which falls into the detector
* (due to slits in the direction perpendicular to the incident beam/ detector plane).
*/
class PowderSlitApertureCorr:public ScatteringCorr
{
   public:
      PowderSlitApertureCorr(const ScatteringData & data);
      virtual ~PowderSlitApertureCorr();
      virtual const string & GetName() const;
      virtual const string & GetClassName() const;
   protected:
      virtual void CalcCorr() const;
};

class TextureMarchDollase;

/** One texture phase for the March-Dollase model.
*
*/
struct TexturePhaseMarchDollase
{
   TexturePhaseMarchDollase(const REAL f, const REAL c,const REAL h,const REAL k, const REAL l,
                            TextureMarchDollase &);
   ~TexturePhaseMarchDollase();
   const string& GetClassName()const;
   const string& GetName()const;
   void SetPar(const REAL f, const REAL c,const REAL h,const REAL k, const REAL l);
   void XMLOutput(ostream &os,int indent=0)const;
   void XMLInput(istream &is,const XMLCrystTag &tag);
   REAL mFraction,mMarchCoeff,mH,mK,mL;
   /// Norm of the (HKL) vector, to keep it constant during optimization
   mutable REAL mNorm;
   /// The parent TextureMarchDollase object.
   TextureMarchDollase *mpTextureMarchDollase;
   /// Values of parameters towards which the optimization is biased (if biasing
   /// is used). These are normally dynamically updated to the last "best" values found.
   mutable REAL mBiasFraction,mBiasMarchCoeff,mBiasH,mBiasK,mBiasL;
   #ifdef __WX__CRYST__
      WXCrystObjBasic* WXCreate(wxWindow*);
      WXCrystObjBasic* WXGet();
      void WXDelete();
      void WXNotifyDelete();
      WXCrystObjBasic *mpWXCrystObj;
   #endif
};

/** Texture correction using the March-Dollase model.
*
* This can include several phases.
*
*/
class TextureMarchDollase:public ScatteringCorr,public RefinableObj
{
   public:
      TextureMarchDollase(const ScatteringData & data);
      virtual ~TextureMarchDollase();
      virtual const string & GetName() const;
      virtual const string & GetClassName() const;
      void AddPhase(const REAL fraction, const REAL coeffMarch,
                    const REAL h,const REAL k, const REAL l);
      void SetPhasePar(const unsigned int i, const REAL fraction, const REAL coeffMarch,
                       const REAL h,const REAL k, const REAL l);
      void DeletePhase(const unsigned int i);
      unsigned int GetNbPhase() const;
      REAL GetFraction(const unsigned int i)const;
      REAL GetMarchCoeff(const unsigned int i)const;
      REAL GetPhaseH(const unsigned int i)const;
      REAL GetPhaseK(const unsigned int i)const;
      REAL GetPhaseL(const unsigned int i)const;
      virtual void GlobalOptRandomMove(const REAL mutationAmplitude,
                                       const RefParType *type=gpRefParTypeObjCryst);
      virtual REAL GetBiasingCost()const;
      virtual void XMLOutput(ostream &os,int indent=0)const;
      virtual void XMLInput(istream &is,const XMLCrystTag &tag);
      virtual void BeginOptimization(const bool allowApproximations=false,
                                     const bool enableRestraints=false);
      virtual void TagNewBestConfig()const;
   protected:
      virtual void CalcCorr() const;
      void DeleteAllPhase();
      ObjRegistry<TexturePhaseMarchDollase> mPhaseRegistry;
      RefinableObjClock mClockTexturePar;
      /// Number of reflexion for which the calculation is actually done.
      /// This is automaticaly updated during CalcCorr, from the parent
      /// ScatteringData::GetMaxSinThetaOvLambda()
      mutable unsigned long mNbReflUsed;
   #ifdef __WX__CRYST__
   public:
      virtual WXCrystObjBasic* WXCreate(wxWindow*);
   friend class WXTextureMarchDollase;
   #endif
};

/** Texture correction using the Ellipsoidal preferred orientation function.
*
*  Icorr = Iobs[ 1 + (EPR1*h^2 + EPR2*k^2 + EPR3*l^2 + EPR4*2hk + EPR5*2hl + EPR6*2kl) * 0.001d^2 ]^-1.5
*
*/
class TextureEllipsoid:public ScatteringCorr,public RefinableObj
{
   public:
      TextureEllipsoid(const ScatteringData & data, const REAL EPR1=0.0, const REAL EPR2=0.0, const REAL EPR3=0.0,
                       const REAL EPR4=0.0, const REAL EPR5=0.0, const REAL EPR6=0.0);
      virtual ~TextureEllipsoid();
      virtual const string & GetName() const;
      virtual const string & GetClassName() const;
      void SetParams(const REAL EPR1, const REAL EPR2, const REAL EPR3, const REAL EPR4, const REAL EPR5, const REAL EPR6);
      REAL mEPR[6];
      virtual void GlobalOptRandomMove(const REAL mutationAmplitude, const RefParType *type=gpRefParTypeObjCryst);
      virtual void XMLOutput(ostream &os,int indent=0)const;
      virtual void XMLInput(istream &is,const XMLCrystTag &tag);
      virtual void BeginOptimization(const bool allowApproximations=false, const bool enableRestraints=false);
         /// Prepare the refinable parameters list
      void InitRefParList();
         /// Update ellipsoid parameters for tetragonal, trigonal, hexagonal, cubic lattices.
      /// This is needed during Refinement, since for example in a quadratic spg,
      /// only a is refined and we need to have b=a...
      void UpdateEllipsoidPar();
   protected:
      virtual void CalcCorr() const;
      RefinableObjClock mClockTextureEllipsoidPar;
      /// Number of reflexion for which the calculation is actually done.
      /// This is automaticaly updated during CalcCorr, from the parent
      /// ScatteringData::GetMaxSinThetaOvLambda()
      mutable unsigned long mNbReflUsed;

   #ifdef __WX__CRYST__
    public:
      virtual WXCrystObjBasic* WXCreate(wxWindow* parent);
   #endif


};


/** Time-Of-Flight Correction
*
*
* \f$ T = d^4\sin(\theta) \f$
*
* The \theta angle of the detector is ignored, as it is just a scale factor.
*/
class TOFCorr:public ScatteringCorr
{
   public:
      TOFCorr(const ScatteringData & data);
      virtual ~TOFCorr();
      virtual const string & GetName() const;
      virtual const string & GetClassName() const;
   protected:
      virtual void CalcCorr() const;
};

}//namespace
#endif //_OBJCRYST_SCATTERING_CORR_H_
