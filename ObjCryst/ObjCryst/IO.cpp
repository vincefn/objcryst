/*  ObjCryst++ Object-Oriented Crystallographic Library
    (c) 2000-2006 Vincent Favre-Nicolin vincefn@users.sourceforge.net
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
/*
*  source file for XMLInput/XMLOutput in ObjCryst++
*
*/

#include <stdio.h>//for sprintf

#include "ObjCryst/ObjCryst/General.h"
#include "ObjCryst/ObjCryst/IO.h"
#include "ObjCryst/ObjCryst/XMLLoadContext.h"
#include "ObjCryst/ObjCryst/ProjectRootRegistration.h"
#include "ObjCryst/RefinableObj/IO.h"
#include "ObjCryst/RefinableObj/GlobalOptimObj.h"
//#include "ObjCryst/ObjCryst/SpaceGroup.h"
#include "ObjCryst/ObjCryst/Scatterer.h"
#include "ObjCryst/ObjCryst/Crystal.h"
#include "ObjCryst/ObjCryst/ZScatterer.h"
//#include "ObjCryst/ObjCryst/ScatteringData.h"
#include "ObjCryst/ObjCryst/ScatteringPower.h"
#include "ObjCryst/ObjCryst/ScatteringPowerSphere.h"
#include "ObjCryst/ObjCryst/Atom.h"
#include "ObjCryst/ObjCryst/DiffractionDataSingleCrystal.h"
#include "ObjCryst/ObjCryst/PowderPattern.h"
#include "ObjCryst/Quirks/VFNStreamFormat.h"
#include "ObjCryst/ObjCryst/Molecule.h"

#include <iostream>
#include <fstream>
#include <sstream>
#include <stdexcept>
#include <cstdlib>
#include <boost/format.hpp>

//#define USE_BACKGROUND_MAXLIKE_ERROR

namespace ObjCryst
{
////////////////////////////////////////////////////////////////////////
//
//    Global functions
//
////////////////////////////////////////////////////////////////////////

float string2floatC(const string &s)
{
   float v=0;
   stringstream ss(s);
   ss.imbue(std::locale::classic());
   ss>>v;
   return v;
}

float InputFloat(istream &is, const char endchar)
{
   float f=0;
   // Get rid of spaces, returns etc... Stop at the end of the file or if the stream failed
   while(is.good()&&(0==isgraph(is.peek()))) is.get();
   stringstream tmp;
   char c;
   while(true)
   {
      const int next=is.peek();
      if((!is.good())||(endchar==next)||(' '==next)) break;
      is.get(c) ;
      // Explicit typecasting to char otherwise it is understood as an integer number from type charT...
      tmp<<(char)(tolower(c)) ;
   }
   if(tmp.str().find("nan")!=string::npos)
   {
      VFN_DEBUG_MESSAGE("InputFloat(..):"<<tmp.str()<<" -> NAN ! -> 1",9);
      return 1;
   }
   if(tmp.str().find("inf")!=string::npos)
   {
      VFN_DEBUG_MESSAGE("InputFloat(..):"<<tmp.str()<<" -> INF ! -> 1",9);
      return 1;
   }
   tmp.imbue(std::locale::classic());
   tmp>>f;
   VFN_DEBUG_MESSAGE("InputFloat(..):"<<f<<","<<is.good(),3);
   return f;
}

/** Skip whitespace in a list of values, and test if there is another entry to read.
*
* \return true if there is another entry, false if the next tag (normally the
* end tag of the list) was reached, which can be immediately if the list is empty.
* \throw ObjCrystException if the end of the file is reached before the next tag, or if
* the last value could not be read - otherwise the list would be read forever.
*/
static bool HasNextListEntry(istream &is, const string &listName)
{
   while(is.good()&&(0==isgraph(is.peek()))) is.get();
   if(!is.good())
      throw ObjCrystException("XMLInput(): invalid value or unexpected end of file while reading: "+listName);
   return is.peek()!='<';
}

bool ISNAN_OR_INF(REAL r)
{
   #if defined(_MSC_VER) || defined(__BORLANDC__)
   return  _isnan(r) || (!_finite(r));
   #else
   return (isnan(r)!=0) || (isinf(r)!=0);
   #endif
}

void XMLCrystFileSaveGlobal(const string & filename)
{
   VFN_DEBUG_ENTRY("XMLCrystFileSaveGlobal(filename)",5)

   ofstream out(filename.c_str());
   if(!out){};//:TODO:
   XMLCrystFileSaveGlobal(out);
   out.close();
   VFN_DEBUG_EXIT("XMLCrystFileSaveGlobal(filename):End",5)
}

void XMLCrystFileSaveGlobal(ostream &out)
{
   VFN_DEBUG_ENTRY("XMLCrystFileSaveGlobal(ostream)",5)
   out.imbue(std::locale::classic());
   XMLCrystTag tag("ObjCryst");
   time_t date=time(0);
   char strDate[40];
   strftime(strDate,sizeof(strDate),"%Y-%m-%dT%H:%M:%S%Z",gmtime(&date));//%Y-%m-%dT%H:%M:%S%Z
   tag.AddAttribute("Date",strDate);
   tag.AddAttribute("Revision","2024001"); // Update this version number if the format changes
   out<<tag<<endl;

   for(int i=0;i<gCrystalRegistry.GetNb();i++)
      gCrystalRegistry.GetObj(i).XMLOutput(out,1);

   for(int i=0;i<gDiffractionDataSingleCrystalRegistry.GetNb();i++)
      gDiffractionDataSingleCrystalRegistry.GetObj(i).XMLOutput(out,1);

   for(int i=0;i<gPowderPatternRegistry.GetNb();i++)
      gPowderPatternRegistry.GetObj(i).XMLOutput(out,1);

   for(int i=0;i<gOptimizationObjRegistry.GetNb();i++)
      gOptimizationObjRegistry.GetObj(i).XMLOutput(out,1);

   tag.SetIsEndTag(true);
   out<<tag;
   VFN_DEBUG_EXIT("XMLCrystFileSaveGlobal(ostream)",5)
}

ObjRegistry<XMLCrystTag> XMLCrystFileLoadObjectList(const string & filename)
{
   VFN_DEBUG_ENTRY("XMLCrystFileLoadObjectList(filename)",5)

   ifstream is(filename.c_str());
   if(!is){};//:TODO:
   is.imbue(std::locale::classic());
   ObjRegistry<XMLCrystTag> reg;
   for(;;)
   {
      XMLCrystTag *pTag =new XMLCrystTag (is);
      if(true==is.eof())
      {
         VFN_DEBUG_EXIT("XMLCrystFileLoadObjectList(filename):End",5)
         for(int i=0;i<reg.GetNb();i++) reg.GetObj(i).Print();
         is.close();
         return reg;
      }
      //pTag->Print();
      if(("Crystal"==pTag->GetName()||
           "DiffractionDataSingleCrystal"==pTag->GetName()||
           "PowderPattern"==pTag->GetName()||
           "GlobalOptimObj"==pTag->GetName())
          && !(pTag->IsEndTag())) reg.Register(*pTag);
      else delete pTag;
   }
   return reg;
}

template<class T> void XMLCrystFileLoadObject(const string & filename,
                                              const string &tagName,
                                              const string &name, T*obj)
{
   VFN_DEBUG_ENTRY("XMLCrystFileLoadObject(filename,IOCrystTag,T&)",5)

   ifstream is(filename.c_str());
   if(!is){};//:TODO:
   is.imbue(std::locale::classic());
   XMLCrystTag tag;
   while(true)
   {
      is>>tag;
      if(true==is.eof())
      {
         cout<<"XMLCrystFileLoadObject(filename,IOCrystTag,T&):Not Found !"<<endl;
         is.close();
         obj=0;
         VFN_DEBUG_EXIT("XMLCrystFileLoadObject(filename,IOCrystTag,T&)",5)
         return;
      }
      if(tagName!=tag.GetName())continue;
      for(unsigned int i=0;i<tag.GetNbAttribute();i++)
         if("Name"==tag.GetAttributeName(i))
            if(name==tag.GetAttributeValue(i)) break;
   }
   VFN_DEBUG_MESSAGE("XMLCrystFileLoadObject(filename,IOCrystTag,T&):Found"<<tag,5)
   obj = new T;
   obj->XMLInput(is,tag);
   is.close();
   VFN_DEBUG_EXIT("XMLCrystFileLoadObject(filename,IOCrystTag,T&)",5)
}

template void XMLCrystFileLoadObject(const string & ,const string &,const string &,
                                     Crystal*);
template void XMLCrystFileLoadObject(const string & ,const string &,const string &,
                                     PowderPattern*);
template void XMLCrystFileLoadObject(const string & ,const string &,const string &,
                                     DiffractionDataSingleCrystal*);
//template void IOCrystFileLoadObject(const string &,const IOCrystTag &,
//                                    ZScatterer*);
template void XMLCrystFileLoadObject(const string & ,const string &,const string &,
                                     PowderPatternBackground*);
template void XMLCrystFileLoadObject(const string & ,const string &,const string &,
                                     PowderPatternDiffraction*);
template void XMLCrystFileLoadObject(const string & ,const string &,const string &,
                                     MonteCarloObj*);

LoadedObjects::LoadedObjects() = default;
LoadedObjects::LoadedObjects(LoadedObjects &&) noexcept = default;

LoadedObjects::~LoadedObjects()
{
   mOptimizerRoots.clear();
   while(!mRefinableRoots.empty()) mRefinableRoots.pop_back();
   while(!mApprovedRoots.empty()) mApprovedRoots.pop_back();
}

LoadedObjects &LoadedObjects::operator=(LoadedObjects &&other) noexcept
{
   LoadedObjects incoming(std::move(other));
   mOptimizerRoots.swap(incoming.mOptimizerRoots);
   mRefinableRoots.swap(incoming.mRefinableRoots);
   mApprovedRoots.swap(incoming.mApprovedRoots);
   return *this;
}

const std::vector<ref<RefinableObj>> &LoadedObjects::GetRefinableRoots() const noexcept
{
   return mRefinableRoots;
}

std::size_t LoadedObjects::GetNbOptimizerRoots() const noexcept
{
   return mOptimizerRoots.size();
}

OptimizationObj &LoadedObjects::GetOptimizerRoot(std::size_t index) const
{
   return *mOptimizerRoots.at(index);
}

const std::vector<ref<RefinableObj>> &LoadedObjects::GetApprovedRoots() const noexcept
{
   return mApprovedRoots;
}

std::vector<std::unique_ptr<OptimizationObj>> LoadedObjects::TakeOptimizerRoots() noexcept
{
   std::vector<std::unique_ptr<OptimizationObj>> optimizers;
   optimizers.swap(mOptimizerRoots);
   return optimizers;
}

namespace
{
int XMLDocumentSlot()
{
   static const int slot = std::ios_base::xalloc();
   return slot;
}

class XMLDocumentInput
{
   public:
      XMLDocumentInput(std::istream &is,
                       const std::vector<ref<RefinableObj>> &documentRoots,
                       const std::vector<ref<RefinableObj>> &approvedRoots)
         : mStream(is), mExceptions(is.exceptions()), mFlags(is.flags()),
           mPreviousDocument(is.pword(XMLDocumentSlot())),
           mPreviouslyReadingDocument(detail::readingOwnedXMLDocument),
           mDocumentRoots(documentRoots), mApprovedRoots(approvedRoots)
      {
         mStream.pword(XMLDocumentSlot()) = this;
         detail::readingOwnedXMLDocument = true;
      }

      ~XMLDocumentInput()
      {
         mStream.pword(XMLDocumentSlot()) = mPreviousDocument;
         detail::readingOwnedXMLDocument = mPreviouslyReadingDocument;
         mStream.flags(mFlags);
         // exceptions(mask) restores the mask before checking rdstate().
         try { mStream.exceptions(mExceptions); }
         catch(const std::ios_base::failure &) {}
      }

      RefinableObj *FindRoot(const string &name, const string &type) const
      {
         RefinableObj *match = nullptr;
         bool severalMatches = false;
         for(const auto &root : mDocumentRoots)
         {
            if(root->GetClassName() != type || root->GetName() != name) continue;
            severalMatches = match != nullptr;
            match = root.get();
         }
         if(severalMatches)
            (*fpObjCrystInformUser)("XML: several "+type+" objects are named ["+name+"], using the last one");
         if(match != nullptr) return match;

         for(const auto &root : mApprovedRoots)
         {
            if(!root || root->GetClassName() != type || root->GetName() != name) continue;
            if(match != nullptr && match != root.get())
               throw std::runtime_error("Ambiguous approved XML root: "+type+" "+name);
            match = root.get();
         }
         if(match != nullptr) return match;
         throw std::runtime_error("Missing XML root: "+type+" "+name);
      }

   private:
      std::istream &mStream;
      std::ios_base::iostate mExceptions;
      std::ios_base::fmtflags mFlags;
      void *mPreviousDocument;
      bool mPreviouslyReadingDocument;
      const std::vector<ref<RefinableObj>> &mDocumentRoots;
      const std::vector<ref<RefinableObj>> &mApprovedRoots;
};

XMLCrystTag ReadXMLDocumentTag(std::istream &is)
{
   is >> std::ws;
   if(is.eof() || is.get() != '<')
      throw std::runtime_error("Expected an XML tag in the ObjCryst document");
   if(is.peek() == '/')
   {
      string close;
      std::getline(is,close,'>');
      const auto last = close.find_last_not_of(" \t\r\n");
      if(is.eof() || last == string::npos || close.substr(0,last+1) != "/ObjCryst")
         throw std::runtime_error("Expected a closing ObjCryst tag");
      return XMLCrystTag("ObjCryst",true);
   }
   is.unget();
   XMLCrystTag tag(is);
   if(tag.IsEndTag()) throw std::runtime_error("Malformed closing ObjCryst tag");
   return tag;
}
}

RefinableObj *detail::FindXMLReferencedRoot(std::istream &is, const string &name,
                                           const string &type)
{
   const auto *document = static_cast<const XMLDocumentInput *>(is.pword(XMLDocumentSlot()));
   if(document == nullptr) return nullptr;
   return document->FindRoot(name,type);
}

static Crystal &FindXMLCrystal(std::istream &is, const string &name)
{
   auto *root = detail::FindXMLReferencedRoot(is,name,"Crystal");
   if(root == nullptr) return gCrystalRegistry.GetObj(name);
   if(auto *crystal = dynamic_cast<Crystal *>(root)) return *crystal;
   throw std::runtime_error("Invalid XML Crystal root: "+name);
}

static void ValidateXMLCrystalReference(std::istream &is, const XMLCrystTag &tag)
{
   if(is.pword(XMLDocumentSlot()) == nullptr) return;
   unsigned int count = 0;
   for(unsigned int i=0;i<tag.GetNbAttribute();i++)
      if(tag.GetAttributeName(i) == "Crystal") ++count;
   if(count != 1)
      throw std::runtime_error("Expected one Crystal reference for "+tag.GetName());
}

LoadedObjects XMLCrystFileLoadOwnedObjects(std::istream &is)
{
   return XMLCrystFileLoadOwnedObjects(is,{});
}

LoadedObjects XMLCrystFileLoadOwnedObjects(
   std::istream &is, const std::vector<ref<RefinableObj>> &approvedRoots)
{
   LoadedObjects document;
   document.mApprovedRoots = approvedRoots;
   XMLDocumentInput input(is,document.mRefinableRoots,document.mApprovedRoots);
   is.imbue(std::locale::classic());
   try
   {
      // Older object readers assume a next tag or value exists. Throw at the
      // failed read so they unwind even if truncation occurs in a nested list.
      is.exceptions(std::ios_base::failbit | std::ios_base::badbit);
      const auto start = ReadXMLDocumentTag(is);
      if(start.GetName() != "ObjCryst" || start.IsEndTag() || start.IsEmptyTag())
         throw std::runtime_error("Expected an opening ObjCryst tag");

      while(true)
      {
         const auto tag = ReadXMLDocumentTag(is);
         const string &type = tag.GetName();
         if(tag.IsEndTag() && type == "ObjCryst" && !tag.IsEmptyTag()) break;
         if(tag.IsEndTag() || tag.IsEmptyTag() || type == "ObjCryst")
            throw std::runtime_error("Expected an opening ObjCryst object tag: "+type);

         if(type == "GlobalOptimObj")
         {
            std::unique_ptr<MonteCarloObj> optimizer(new MonteCarloObj(detail::StagedRoot{}));
            optimizer->XMLInput(is,tag);
            document.mOptimizerRoots.push_back(std::move(optimizer));
            continue;
         }

         ref<RefinableObj> root;
         if(type == "Crystal") root = ref<Crystal>(new Crystal(detail::StagedRoot{}));
         else if(type == "PowderPattern") root = ref<PowderPattern>(new PowderPattern(detail::StagedRoot{}));
         else if(type == "DiffractionDataSingleCrystal") root = make_ref<DiffractionDataSingleCrystal>(false);
         else throw std::runtime_error("Unknown ObjCryst object tag: "+type);

         root->XMLInput(is,tag);
         document.mRefinableRoots.push_back(std::move(root));
      }
      is >> std::ws;
      if(!is.eof()) throw std::runtime_error("Unexpected input after the closing ObjCryst tag");
   }
   catch(const std::ios_base::failure &)
   {
      throw std::runtime_error("Incomplete or invalid ObjCryst XML input");
   }
   return document;
}

LoadedObjects XMLCrystFileLoadOwnedObjects(const string &filename)
{
   return XMLCrystFileLoadOwnedObjects(filename,{});
}

LoadedObjects XMLCrystFileLoadOwnedObjects(
   const string &filename, const std::vector<ref<RefinableObj>> &approvedRoots)
{
   std::ifstream is(filename.c_str());
   if(!is) throw std::runtime_error("Failed to open ObjCryst XML file: "+filename);
   return XMLCrystFileLoadOwnedObjects(is,approvedRoots);
}

void XMLCrystFileLoadAllObject(const string & filename)
{
   VFN_DEBUG_ENTRY("XMLCrystFileLoadAllObject(filename,)",5)
   ifstream is(filename.c_str());
   if(is.fail()) throw ObjCrystException("XMLCrystFileLoadAllObject()   failed input");
   XMLCrystFileLoadAllObject(is);
   (*fpObjCrystInformUser)("Finished loading XML file:"+filename);
   VFN_DEBUG_EXIT("XMLCrystFileLoadAllObject(filename,)",5)
}
void XMLCrystFileLoadAllObject(istream &is)
{
   VFN_DEBUG_ENTRY("XMLCrystFileLoadAllObject(istream)",5)
   is.imbue(std::locale::classic());
   XMLCrystTag tag;
   do {is>>tag;} while(("ObjCryst"!=tag.GetName()) && (false==is.eof()));

   while(false==is.eof())
   {
      XMLCrystTag tag(is);
      if(true==is.eof()) break;
      if(tag.GetName()=="Crystal")
      {
         Crystal* obj = new Crystal;
         obj->XMLInput(is,tag);
         (*fpObjCrystInformUser)("XML: finished reading Crystal object:"+obj->GetName());
      }
      if(tag.GetName()=="PowderPattern")
      {
         PowderPattern* obj = new PowderPattern;
         obj->XMLInput(is,tag);
         (*fpObjCrystInformUser)("XML: finished reading Powder Pattern object:"+obj->GetName());
      }
      if(tag.GetName()=="DiffractionDataSingleCrystal")
      {
         DiffractionDataSingleCrystal* obj = new DiffractionDataSingleCrystal;
         obj->XMLInput(is,tag);
         (*fpObjCrystInformUser)("XML: finished reading Single Crystal Diffraction object:"+obj->GetName());
      }
      if(tag.GetName()=="GlobalOptimObj")
      {
         MonteCarloObj* obj = new MonteCarloObj;
         obj->XMLInput(is,tag);
         (*fpObjCrystInformUser)("XML: finished reading Global Optimization object:"+obj->GetName());
      }
   }
   (*fpObjCrystInformUser)("Finished loading XML");
   VFN_DEBUG_EXIT("XMLCrystFileLoadAllObject(istream)",5)
}
////////////////////////////////////////////////////////////////////////
//
//    I/O ScatteringPowerAtom
//
////////////////////////////////////////////////////////////////////////
void ScatteringPowerAtom::XMLOutput(ostream &os,int indent)const
{
   VFN_DEBUG_ENTRY("ScatteringPowerAtom::XMLOutput():"<<this->GetName(),5)
   for(int i=0;i<indent;i++) os << "  " ;
   XMLCrystTag tag("ScatteringPowerAtom");
   tag.AddAttribute("Name",mName);
   tag.AddAttribute("Symbol",mSymbol);
   os <<tag<<endl;

   this->GetPar(&mBiso).XMLOutput(os,"Biso",indent+1);
   os<<endl;
   if(false==this->mIsIsotropic)
   {
      REAL* bdata = (REAL*) mB.data();
      this->GetPar(&bdata[0]).XMLOutput(os,"B11",indent+1);
      os<<endl;
      this->GetPar(&bdata[1]).XMLOutput(os,"B22",indent+1);
      os<<endl;
      this->GetPar(&bdata[2]).XMLOutput(os,"B33",indent+1);
      os<<endl;
      this->GetPar(&bdata[3]).XMLOutput(os,"B12",indent+1);
      os<<endl;
      this->GetPar(&bdata[4]).XMLOutput(os,"B13",indent+1);
      os<<endl;
      this->GetPar(&bdata[5]).XMLOutput(os,"B23",indent+1);
      os<<endl;
   }

   this->GetPar("ML Error").XMLOutput(os,"ML Error",indent+1);
   os <<endl;

   this->GetPar("ML-Nb Ghost Atoms").XMLOutput(os,"ML-NbGhost",indent+1);
   os <<endl;

   this->GetPar("Formal Charge").XMLOutput(os,"Formal Charge",indent+1);
   os <<endl;

   for(int i=0;i<=indent;i++) os << "  " ;
   XMLCrystTag tag2("RGBColour");
   os << tag2
      << mColourRGB[0]<<" "
      << mColourRGB[1]<<" "
      << mColourRGB[2];
   tag2.SetIsEndTag(true);
   os << tag2<<endl;

   tag.SetIsEndTag(true);
   for(int i=0;i<indent;i++) os << "  " ;
   os <<tag<<endl;
   VFN_DEBUG_EXIT("ScatteringPowerAtom::XMLOutput():"<<this->GetName(),5)
}

void ScatteringPowerAtom::XMLInput(istream &is,const XMLCrystTag &tagg)
{
   VFN_DEBUG_ENTRY("ScatteringPowerAtom::XMLInput():"<<this->GetName(),5)
   for(unsigned int i=0;i<tagg.GetNbAttribute();i++)
   {
      if("Name"==tagg.GetAttributeName(i)) this->SetName(tagg.GetAttributeValue(i));
      if("Symbol"==tagg.GetAttributeName(i)) mSymbol=tagg.GetAttributeValue(i);
   }
   (*fpObjCrystInformUser)("Input ScatteringPowerAtom:"+mName+"("+mSymbol+")");
   this->Init(mName,mSymbol,mBiso);
   while(true)
   {
      XMLCrystTag tag(is);
      if(("ScatteringPowerAtom"==tag.GetName())&&tag.IsEndTag())
      {
         VFN_DEBUG_EXIT("ScatteringPowerAtom::Exit():"<<this->GetName(),5)
         return;
      }
      if("RGBColour"==tag.GetName())
      {
         float r,g,b;
         is>>r>>g>>b;
         this->SetColour(r,g,b);
         XMLCrystTag junk(is);
      }
      if("Par"==tag.GetName())
      {
         for(unsigned int i=0;i<tag.GetNbAttribute();i++)
         {
            if("Name"==tag.GetAttributeName(i))
            {
               if("Biso"==tag.GetAttributeValue(i))
               {
                  this->GetPar(&mBiso).XMLInput(is,tag);
                  this->mIsIsotropic = true;
                  break;
               }
               if("B11"==tag.GetAttributeValue(i))
               {
                  this->GetPar(&mB.data()[0]).XMLInput(is,tag);
                  this->mIsIsotropic = false;
                  break;
               }
               if("B22"==tag.GetAttributeValue(i))
               {
                  this->GetPar(&mB.data()[1]).XMLInput(is,tag);
                  this->mIsIsotropic = false;
                  break;
               }
               if("B33"==tag.GetAttributeValue(i))
               {
                  this->GetPar(&mB.data()[2]).XMLInput(is,tag);
                  this->mIsIsotropic = false;
                  break;
               }
               if("B12"==tag.GetAttributeValue(i))
               {
                  this->GetPar(&mB.data()[3]).XMLInput(is,tag);
                  this->mIsIsotropic = false;
                  break;
               }
               if("B13"==tag.GetAttributeValue(i))
               {
                  this->GetPar(&mB.data()[4]).XMLInput(is,tag);
                  this->mIsIsotropic = false;
                  break;
               }
               if("B23"==tag.GetAttributeValue(i))
               {
                  this->GetPar(&mB.data()[5]).XMLInput(is,tag);
                  this->mIsIsotropic = false;
                  break;
               }
               if("ML Error"==tag.GetAttributeValue(i))
               {
                  this->GetPar("ML Error").XMLInput(is,tag);
                  break;
               }
               if("ML-NbGhost"==tag.GetAttributeValue(i))
               {
                  this->GetPar("ML-Nb Ghost Atoms").XMLInput(is,tag);
                  break;
               }
               if("Formal Charge"==tag.GetAttributeValue(i))
               {
                  this->GetPar("Formal Charge").XMLInput(is,tag);
                  break;
               }
            }
         }
         continue;
      }
   }
}
////////////////////////////////////////////////////////////////////////
//
//    I/O Atom
//
////////////////////////////////////////////////////////////////////////
void Atom::XMLOutput(ostream &os,int indent)const
{
   VFN_DEBUG_ENTRY("Atom::XMLOutput():"<<this->GetName(),5)
   for(int i=0;i<indent;i++) os << "  " ;
   XMLCrystTag tag("Atom");
   tag.AddAttribute("Name",mName);
   tag.AddAttribute("ScattPow",mpScattPowAtom->GetName());
   os <<tag;
   os <<endl;
   indent++;

   this->GetPar(mXYZ.data()+0).XMLOutput(os,"x",indent);
   os <<endl;

   this->GetPar(mXYZ.data()+1).XMLOutput(os,"y",indent);
   os <<endl;

   this->GetPar(mXYZ.data()+2).XMLOutput(os,"z",indent);
   os <<endl;

   this->GetPar(&mOccupancy).XMLOutput(os,"Occup",indent);
   os <<endl;

   tag.SetIsEndTag(true);
   indent--;
   for(int i=0;i<indent;i++) os << "  " ;
   os <<tag<<endl;

   VFN_DEBUG_EXIT("Atom::XMLOutput():"<<this->GetName(),5)
}

void Atom::XMLInput(istream &is,const XMLCrystTag &tagg)
{
   VFN_DEBUG_ENTRY("Atom::XMLInput():"<<this->GetName(),5)
   string scattPowName;
   for(unsigned int i=0;i<tagg.GetNbAttribute();i++)
   {
      if("Name"==tagg.GetAttributeName(i)) this->SetName(tagg.GetAttributeValue(i));
      if("ScattPow"==tagg.GetAttributeName(i)) scattPowName=tagg.GetAttributeValue(i);
   }
   (*fpObjCrystInformUser)("XML: Loading Atom:"+this->GetName());
   const ScatteringPower* scattPow=
         &(this->GetCrystal().GetScatteringPowerRegistry().GetObj(scattPowName));
   VFN_DEBUG_MESSAGE("Found Scattering Power:"<< scattPowName<<" at "<<scattPow,4);
   this->Init(0,0,0,mName,scattPow,1);
   while(true)
   {
      XMLCrystTag tag(is);
      if(("Atom"==tag.GetName())&&tag.IsEndTag())
      {
         VFN_DEBUG_EXIT("Atom::Exit():"<<this->GetName(),5)
         return;
      }
      if("Par"==tag.GetName())
      {
         for(unsigned int i=0;i<tag.GetNbAttribute();i++)
         {
            if("Name"==tag.GetAttributeName(i))
            {
               if("x"==tag.GetAttributeValue(i))
               {
                  this->GetPar(mXYZ.data()+0).XMLInput(is,tag);
                  break;
               }
               if("y"==tag.GetAttributeValue(i))
               {
                  this->GetPar(mXYZ.data()+1).XMLInput(is,tag);
                  break;
               }
               if("z"==tag.GetAttributeValue(i))
               {
                  this->GetPar(mXYZ.data()+2).XMLInput(is,tag);
                  break;
               }
               if("Occup"==tag.GetAttributeValue(i))
               {
                  this->GetPar(&mOccupancy).XMLInput(is,tag);
                  break;
               }
            }
         }
         continue;
      }
   }
}
////////////////////////////////////////////////////////////////////////
//
//    I/O ZAtom
//
////////////////////////////////////////////////////////////////////////
void ZAtom::XMLOutput(ostream &os,int indent)const
{
   VFN_DEBUG_ENTRY("ZAtom::XMLOutput():"<<this->GetName(),5)
   for(int i=0;i<indent;i++) os << "  " ;
   XMLCrystTag tag("ZAtom");
   tag.AddAttribute("Name",mName);
   if(0!=this->GetScatteringPower())//else it is a dummy atom
      tag.AddAttribute("ScattPow",this->GetScatteringPower()->GetName());

   tag.AddAttribute("BondAtom",this->GetZScatterer()
                                       .GetZAtomRegistry()
                                          .GetObj(this->GetZBondAtom())
                                             .GetName());
   tag.AddAttribute("AngleAtom",this->GetZScatterer()
                                       .GetZAtomRegistry()
                                          .GetObj(this->GetZAngleAtom())
                                             .GetName());
   tag.AddAttribute("DihedAtom",this->GetZScatterer()
                                       .GetZAtomRegistry()
                                          .GetObj(this->GetZDihedralAngleAtom())
                                             .GetName());
   os <<tag<<endl;
   indent++;


   this->GetZScatterer().GetPar(&mBondLength).XMLOutput(os,"BondLength",indent);
   os <<endl;

   this->GetZScatterer().GetPar(&mAngle).XMLOutput(os,"Angle",indent);
   os <<endl;

   this->GetZScatterer().GetPar(&mDihed).XMLOutput(os,"DihedAng",indent);
   os <<endl;

   this->GetZScatterer().GetPar(&mOccupancy).XMLOutput(os,"Occup",indent);
   os <<endl;

   indent--;
   tag.SetIsEndTag(true);
   for(int i=0;i<indent;i++) os << "  " ;
   os <<tag<<endl;
   VFN_DEBUG_EXIT("ZAtom::XMLOutput():"<<this->GetName(),5)
}

void ZAtom::XMLInput(istream &is,const XMLCrystTag &tagg)
{
   VFN_DEBUG_ENTRY("ZAtom::XMLInput():"<<this->GetName(),5)
   for(unsigned int i=0;i<tagg.GetNbAttribute();i++)
   {
      if("Name"==tagg.GetAttributeName(i))
      {
         this->SetName(tagg.GetAttributeValue(i));
         continue;
      }
      if("ScattPow"==tagg.GetAttributeName(i))
      {
         const ScatteringPower* scattPow=&(this->GetZScatterer()
                                                   .GetCrystal()
                                                      .GetScatteringPowerRegistry()
                                                         .GetObj(tagg.GetAttributeValue(i)));
         this->SetScatteringPower(scattPow);
         continue;
      }
      if("BondAtom"==tagg.GetAttributeName(i))
      {
         mAtomBond=this->GetZScatterer().GetZAtomRegistry().Find(tagg.GetAttributeValue(i));
         continue;
      }
      if("AngleAtom"==tagg.GetAttributeName(i))
      {
         mAtomAngle=this->GetZScatterer().GetZAtomRegistry().Find(tagg.GetAttributeValue(i));
         continue;
      }
      if("DihedAtom"==tagg.GetAttributeName(i))
      {
         mAtomDihed=this->GetZScatterer().GetZAtomRegistry().Find(tagg.GetAttributeValue(i));
         continue;
      }
   }
   while(true)
   {
      XMLCrystTag tag(is);
      if(("ZAtom"==tag.GetName())&&tag.IsEndTag())
      {
         VFN_DEBUG_EXIT("ZAtom::Exit():"<<this->GetName(),5)
         return;
      }
      if("Par"==tag.GetName())
      {
         for(unsigned int i=0;i<tag.GetNbAttribute();i++)
         {
            if("Name"==tag.GetAttributeName(i))
            {
               if("BondLength"==tag.GetAttributeValue(i))
               {
                  this->GetZScatterer().GetPar(&mBondLength).XMLInput(is,tag);
                  break;
               }
               if("Angle"==tag.GetAttributeValue(i))
               {
                  this->GetZScatterer().GetPar(&mAngle).XMLInput(is,tag);
                  break;
               }
               if("DihedAng"==tag.GetAttributeValue(i))
               {
                  this->GetZScatterer().GetPar(&mDihed).XMLInput(is,tag);
                  break;
               }
               if("Occup"==tag.GetAttributeValue(i))
               {
                  this->GetZScatterer().GetPar(&mOccupancy).XMLInput(is,tag);
                  break;
               }
            }
         }
         continue;
      }
   }
}

////////////////////////////////////////////////////////////////////////
//
//    I/O ZScatterer
//
////////////////////////////////////////////////////////////////////////
void ZScatterer::XMLOutput(ostream &os,int indent)const
{
   VFN_DEBUG_ENTRY("ZScatterer::XMLOutput():"<<this->GetName(),5)
   for(int i=0;i<indent;i++) os << "  " ;
   XMLCrystTag tag("ZScatterer");
   tag.AddAttribute("Name",mName);
   os <<tag<<endl;
   indent++;

   this->GetPar(mXYZ.data()+0).XMLOutput(os,"x",indent);
   os <<endl;

   this->GetPar(mXYZ.data()+1).XMLOutput(os,"y",indent);
   os <<endl;

   this->GetPar(mXYZ.data()+2).XMLOutput(os,"z",indent);
   os <<endl;

   this->GetPar(&mOccupancy).XMLOutput(os,"Occup",indent);
   os <<endl;

   this->GetPar(&mPhi).XMLOutput(os,"Phi",indent);
   os <<endl;

   this->GetPar(&mChi).XMLOutput(os,"Chi",indent);
   os <<endl;

   this->GetPar(&mPsi).XMLOutput(os,"Psi",indent);
   os <<endl;

   for(int i=0;i<mZAtomRegistry.GetNb();i++) mZAtomRegistry.GetObj(i).XMLOutput(os,indent);

   if(mZAtomRegistry.GetNb()>0)
   {
      for(int i=0;i<=indent;i++) os << "  " ;
      XMLCrystTag tag2("PivotAtom",false,true);
      tag2.AddAttribute("Name",this->GetZAtomRegistry().GetObj(mCenterAtomIndex).GetName());
      os <<tag2<<endl;
   }

   indent--;
   tag.SetIsEndTag(true);
   for(int i=0;i<indent;i++) os << "  " ;
   os <<tag<<endl;
   VFN_DEBUG_EXIT("ZScatterer::XMLOutput():"<<this->GetName(),5)
}

void ZScatterer::XMLInput(istream &is,const XMLCrystTag &tagg)
{
   VFN_DEBUG_ENTRY("ZScatterer::XMLInput():"<<this->GetName(),5)
   for(unsigned int i=0;i<tagg.GetNbAttribute();i++)
   {
      if("Name"==tagg.GetAttributeName(i)) this->SetName(tagg.GetAttributeValue(i));
   }
   (*fpObjCrystInformUser)("XML: Loading ZScatterer:"+this->GetName());
   while(true)
   {
      XMLCrystTag tag(is);
      if(("ZScatterer"==tag.GetName())&&tag.IsEndTag())
      {
         VFN_DEBUG_EXIT("ZScatterer::Exit():"<<this->GetName(),5)
         return;
      }
      if("Par"==tag.GetName())
      {
         for(unsigned int i=0;i<tag.GetNbAttribute();i++)
         {
            if("Name"==tag.GetAttributeName(i))
            {
               if("x"==tag.GetAttributeValue(i))
               {
                  this->GetPar(mXYZ.data()+0).XMLInput(is,tag);
                  break;
               }
               if("y"==tag.GetAttributeValue(i))
               {
                  this->GetPar(mXYZ.data()+1).XMLInput(is,tag);
                  break;
               }
               if("z"==tag.GetAttributeValue(i))
               {
                  this->GetPar(mXYZ.data()+2).XMLInput(is,tag);
                  break;
               }
               if("Occup"==tag.GetAttributeValue(i))
               {
                  this->GetPar(&mOccupancy).XMLInput(is,tag);
                  break;
               }
               if("Phi"==tag.GetAttributeValue(i))
               {
                  this->GetPar(&mPhi).XMLInput(is,tag);
                  break;
               }
               if("Chi"==tag.GetAttributeValue(i))
               {
                  this->GetPar(&mChi).XMLInput(is,tag);
                  break;
               }
               if("Psi"==tag.GetAttributeValue(i))
               {
                  this->GetPar(&mPsi).XMLInput(is,tag);
                  break;
               }
            }
         }
         continue;
      }
      if("ZAtom"==tag.GetName())
      {
         //we must take care of possible dummy atoms
         const ScatteringPower* scattPow=0;
         for(unsigned int i=0;i<tag.GetNbAttribute();i++)
            if("ScattPow"==tag.GetAttributeName(i))
               scattPow=&(this->GetCrystal().GetScatteringPowerRegistry()
                                                .GetObj(tag.GetAttributeValue(i)));
         const long nb=mZAtomRegistry.GetNb();
         this->AddAtom("",scattPow,0,0,0,0,0,1);
         mZAtomRegistry.GetObj(nb).XMLInput(is,tag);
         // Update the name of refinable parameters
         {
            char buf [20];
            sprintf(buf,"%d-%d",(int)nb,(int)(mZAtomRegistry.GetObj(nb).GetZBondAtom()));
            this->GetPar(&(mZAtomRegistry.GetObj(nb).mBondLength))
               .SetName("Length"+(string)buf);

            sprintf(buf,"%d-%d-%d",(int)nb,(int)(mZAtomRegistry.GetObj(nb).GetZBondAtom()),
                                   (int)(mZAtomRegistry.GetObj(nb).GetZAngleAtom()));
            this->GetPar(&(mZAtomRegistry.GetObj(nb).mAngle))
               .SetName("Angle"+(string)buf);

            sprintf(buf,"%d-%d-%d-%d",(int)nb,(int)(mZAtomRegistry.GetObj(nb).GetZBondAtom()),
                                      (int)(mZAtomRegistry.GetObj(nb).GetZAngleAtom()),
                                      (int)(mZAtomRegistry.GetObj(nb).GetZDihedralAngleAtom()));
            this->GetPar(&(mZAtomRegistry.GetObj(nb).mDihed))
               .SetName("Dihed"+(string)buf);
         }
      }
      if("PivotAtom"==tag.GetName())
      {
         for(unsigned int i=0;i<tag.GetNbAttribute();i++)
            if("Name"==tag.GetAttributeName(i))
            {
               mCenterAtomIndex=this->GetZAtomRegistry().Find(tag.GetAttributeValue(i));
            }
      }
   }
}
////////////////////////////////////////////////////////////////////////
//
//    I/O Crystal
//
////////////////////////////////////////////////////////////////////////
void Crystal::XMLOutput(ostream &os,int indent)const
{
   VFN_DEBUG_ENTRY("Crystal::XMLOutput():"<<this->GetName(),5)

   for(int i=0;i<indent;i++) os << "  " ;
   XMLCrystTag tag("Crystal");
   tag.AddAttribute("Name",mName);
   tag.AddAttribute("SpaceGroup",this->GetSpaceGroup().GetName());
   os <<tag<<endl;
   indent++;

   // :TODO:
   this->GetPar("a").XMLOutput(os,"a",indent);
   os <<endl;

   this->GetPar("b").XMLOutput(os,"b",indent);
   os <<endl;

   this->GetPar("c").XMLOutput(os,"c",indent);
   os <<endl;

   this->GetPar("alpha").XMLOutput(os,"alpha",indent);
   os <<endl;

   this->GetPar("beta").XMLOutput(os,"beta",indent);
   os <<endl;

   this->GetPar("gamma").XMLOutput(os,"gamma",indent);
   os <<endl;

   for(unsigned int i=0;i<this->GetNbOption();i++)
   {
      this->GetOption(i).XMLOutput(os,indent);
      os <<endl<<endl;
   }

   for(int i=0;i<mScatteringPowerRegistry.GetNb();i++)
      mScatteringPowerRegistry.GetObj(i).XMLOutput(os,indent);
   os <<endl;
   for(int i=0;i<mScattererRegistry.GetNb();i++)
      mScattererRegistry.GetObj(i).XMLOutput(os,indent);
   os <<endl;

   if(mvBumpMergePar.size()>0)
   {
      VBumpMergePar::const_iterator pos;
      for(pos=mvBumpMergePar.begin();pos!=mvBumpMergePar.end();pos++)
      {
         for(int k=0;k<=indent;k++) os << "  " ;
         XMLCrystTag tagBump("AntiBumpDistance");
         tagBump.AddAttribute("ScattPow1",pos->first.first->GetName());
         tagBump.AddAttribute("ScattPow2",pos->first.second->GetName());
         {
            stringstream ss;
            ss << pos->second.mCanOverlap;
            tagBump.AddAttribute("AllowMerge",ss.str());
         }
         os<<tagBump;
         tagBump.SetIsEndTag(true);
         os<<sqrt(pos->second.mDist2)<<tagBump<<endl;
      }
      for(int k=0;k<=indent;k++) os << "  " ;
      XMLCrystTag tag2("AntiBumpScale");
      os << tag2<< mBumpMergeScale;
      tag2.SetIsEndTag(true);
      os << tag2<<endl;
   }
   if(mvBondValenceRo.size()>0)
   {
      map<pair<const ScatteringPower*,const ScatteringPower*>, REAL>::const_iterator pos;
      for(pos=mvBondValenceRo.begin();pos!=mvBondValenceRo.end();pos++)
      {
         for(int k=0;k<=indent;k++) os << "  " ;
         XMLCrystTag tagBVRo("BondValenceRo");
         tagBVRo.AddAttribute("ScattPow1",pos->first.first->GetName());
         tagBVRo.AddAttribute("ScattPow2",pos->first.second->GetName());
         os<<tagBVRo;
         tagBVRo.SetIsEndTag(true);
         os<<pos->second<<tagBVRo<<endl;
      }
      for(int k=0;k<=indent;k++) os << "  " ;
      XMLCrystTag tag2("BondValenceCostScale");
      os << tag2<< mBondValenceCostScale;
      tag2.SetIsEndTag(true);
      os << tag2<<endl;
   }
   if(mInterMolDistList.size()>0) {
       for(int i=0;i<mInterMolDistList.size();i++) {
           for(int k=0;k<=indent;k++) os << "  " ;
           XMLCrystTag tagIMD("InterMolecularDistRestr", false, true);

           string tmpAt1 = mInterMolDistList[i].get_list_At1();
           tagIMD.AddAttribute("At1",tmpAt1);

           string tmpAt2 = mInterMolDistList[i].get_list_At2();
           /*
           for(int j=0;j<mInterMolDistList[i].mAt2.size();j++) {
               tmpAt2 +=mInterMolDistList[i].mAt2[j];
               if(j<(mInterMolDistList[i].mAt2.size()-1)) {
                   tmpAt2 += " ";
               }
           }
           */
           tagIMD.AddAttribute("At2",tmpAt2);
           tagIMD.AddAttribute("Dist",std::to_string(sqrt(mInterMolDistList[i].mDist2)));
           tagIMD.AddAttribute("Delta",std::to_string(mInterMolDistList[i].mDelta));
           tagIMD.AddAttribute("Sigma",std::to_string(mInterMolDistList[i].mSig));
           os<<tagIMD;
           os<<endl;
       }
       for(int k=0;k<=indent;k++) os << "  " ;
       XMLCrystTag tag2("InterMolDistScale");
       os << tag2<< mInterMolDistCostScale;
       tag2.SetIsEndTag(true);
       os << tag2<<endl;

       for(int k=0;k<=indent;k++) os << "  " ;
       XMLCrystTag tag3("mCostCalcMethod");
       os << tag3<< mCostCalcMethod;
       tag3.SetIsEndTag(true);
       os << tag3<<endl;

       for(int k=0;k<=indent;k++) os << "  " ;
       XMLCrystTag tag4("mDistMaxMultiplier");
       os << tag4<< mDistMaxMultiplier;
       tag4.SetIsEndTag(true);
       os << tag4<<endl;
   }
   indent--;
   tag.SetIsEndTag(true);
   for(int i=0;i<indent;i++) os << "  " ;
   os <<tag<<endl;
   VFN_DEBUG_EXIT("Crystal::XMLOutput():"<<this->GetName(),5)
}

void Crystal::XMLInput(istream &is,const XMLCrystTag &tagg)
{
   VFN_DEBUG_ENTRY("Crystal::XMLInput():"<<this->GetName(),5)
   (*fpObjCrystInformUser)("XML: Loading Crystal:");
   // Detach old children before releasing their references.
   while(mScattererRegistry.GetNb())
      RemoveScatterer(&mScattererRegistry.GetObj(mScattererRegistry.GetNb()-1));

   std::list<ref<ScatteringPowerAtom>> vold_scattpow;
   if(mReuseScatteringPowers)
      for(auto* power : mScatteringPowerRegistry)
         if(auto* atom=dynamic_cast<ScatteringPowerAtom*>(power))
            vold_scattpow.emplace_back(atom);
   while(mScatteringPowerRegistry.GetNb())
      RemoveScatteringPower(&mScatteringPowerRegistry.GetObj(mScatteringPowerRegistry.GetNb()-1));

   for(unsigned int i=0;i<tagg.GetNbAttribute();i++)
   {
      if("Name"==tagg.GetAttributeName(i)) this->SetName(tagg.GetAttributeValue(i));
      if("SpaceGroup"==tagg.GetAttributeName(i))
          this->Init(1,2,3,M_PI/2,M_PI/2,M_PI/2,tagg.GetAttributeValue(i),this->GetName());
   }
   (*fpObjCrystInformUser)("XML: Loading Crystal:"+this->GetName()+"(spg:"+this->GetSpaceGroup().GetName()+")");
   while(true)
   {
      XMLCrystTag tag(is);
      if(("Crystal"==tag.GetName())&&tag.IsEndTag())
      {
         this->UpdateDisplay();
         VFN_DEBUG_EXIT("Crystal::Exit():"<<this->GetName(),5)
         return;
      }
      if("Par"==tag.GetName())
      {
         for(unsigned int i=0;i<tag.GetNbAttribute();i++)
         {
            if("Name"==tag.GetAttributeName(i))
            {
               this->GetPar(tag.GetAttributeValue(i)).XMLInput(is,tag);
            }
         }
         continue;
      }
      if("Option"==tag.GetName())
      {
         for(unsigned int i=0;i<tag.GetNbAttribute();i++)
            if("Name"==tag.GetAttributeName(i))
               mOptionRegistry.GetObj(tag.GetAttributeValue(i)).XMLInput(is,tag);
         this->InitRefParList();// Fix the "used" tag of refinable par after options
         continue;
      }
      if("AntiBumpDistance"==tag.GetName())
      {
         float dist;
         bool useMerge=false;
         bool allowMerge;
         string scattPow1;
         string scattPow2;
         for(unsigned int i=0;i<tag.GetNbAttribute();i++)
         {
            if("AllowMerge"==tag.GetAttributeName(i))
            {
               stringstream ss(tag.GetAttributeValue(i));
               ss >>allowMerge;
               useMerge=true;
               continue;
            }
            if("ScattPow1"==tag.GetAttributeName(i)) scattPow1=tag.GetAttributeValue(i);
            if("ScattPow2"==tag.GetAttributeName(i)) scattPow2=tag.GetAttributeValue(i);
         }
         is>>dist;
         XMLCrystTag junk(is);//end tag
         if(useMerge)
            this->SetBumpMergeDistance(mScatteringPowerRegistry.GetObj(scattPow1),
                                    mScatteringPowerRegistry.GetObj(scattPow2),
                                    dist,allowMerge);
         else this->SetBumpMergeDistance(mScatteringPowerRegistry.GetObj(scattPow1),
                                    mScatteringPowerRegistry.GetObj(scattPow2),
                                    dist);
         continue;
      }
      if("BondValenceRo"==tag.GetName())
      {
         float ro;
         string scattPow1;
         string scattPow2;
         for(unsigned int i=0;i<tag.GetNbAttribute();i++)
         {
            if("ScattPow1"==tag.GetAttributeName(i)) scattPow1=tag.GetAttributeValue(i);
            if("ScattPow2"==tag.GetAttributeName(i)) scattPow2=tag.GetAttributeValue(i);
         }
         is>>ro;
         XMLCrystTag junk(is);//end tag
         this->AddBondValenceRo(mScatteringPowerRegistry.GetObj(scattPow1),
                                mScatteringPowerRegistry.GetObj(scattPow2),ro);
         continue;
      }
      if("AntiBumpScale"==tag.GetName())
      {
         is>>mBumpMergeScale;
         XMLCrystTag junk(is);
      }
      if("BondValenceCostScale"==tag.GetName())
      {
         is>>mBondValenceCostScale;
         XMLCrystTag junk(is);
      }
      if("InterMolecularDistRestr"==tag.GetName())
      {
         vector<string> At1;
         vector<string> At2;
         string Dist;
         string Sigma;
         string Delta;

         bool er=false;
         for(unsigned int i=0;i<tag.GetNbAttribute();i++)
         {
            if("At1"==tag.GetAttributeName(i)) {
                string tmpAt1=tag.GetAttributeValue(i);
                if(tmpAt1.length()==0) {
                    er = true;
                    break;
                }
                stringstream ss(tmpAt1);
                string word;
                while (ss >> word) {
                    At1.push_back(word);
                }
                if(At1.size()==0) {
                    er = true;
                    break;
                }
            }
            if("At2"==tag.GetAttributeName(i)) {
                string tmpAt2=tag.GetAttributeValue(i);
                if(tmpAt2.length()==0) {
                    er = true;
                    break;
                }
                stringstream ss(tmpAt2);
                string word;
                while (ss >> word) {
                    At2.push_back(word);
                }
                if(At2.size()==0) {
                    er = true;
                    break;
                }
            }
            if("Dist"==tag.GetAttributeName(i)) {
                Dist=tag.GetAttributeValue(i);
                if(Dist.length()==0) {
                    er = true;
                    break;
                }
            }
            if("Sigma"==tag.GetAttributeName(i)) {
                Sigma=tag.GetAttributeValue(i);
                if(Sigma.length()==0) {
                    er = true;
                    break;
                }
            }
            if("Delta"==tag.GetAttributeName(i)) {
                Delta=tag.GetAttributeValue(i);
                if(Delta.length()==0) {
                    er = true;
                    break;
                }
            }
         }
         if(!er) {
            this->SetNewInterMolDist(At1, At2, stof(Dist), stof(Sigma), stof(Delta));
         }
         continue;
      }
      if("InterMolDistScale"==tag.GetName())
      {
         is>>mInterMolDistCostScale;
         XMLCrystTag junk(is);
      }
      if("mCostCalcMethod"==tag.GetName())
      {
         is>>mCostCalcMethod;
         XMLCrystTag junk(is);
      }
      if("mDistMaxMultiplier"==tag.GetName())
      {
         is>>mDistMaxMultiplier;
         XMLCrystTag junk(is);
      }
      if("Atom"==tag.GetName())
      {
         VFN_DEBUG_ENTRY("Crystal::XMLInput():reading an Atom",5)
         auto at=make_ref<Atom>();
         at->SetCrystal(*this);
         at->XMLInput(is,tag);
         this->AddScatterer(at.get());
         VFN_DEBUG_EXIT("Crystal::XMLInput():reading an Atom",5)
         continue;
      }
      if("ScatteringPowerAtom"==tag.GetName())
      {
         VFN_DEBUG_ENTRY("Crystal::XMLInput():reading a ScatteringPowerAtom",5)
         VFN_DEBUG_MESSAGE("Crystal::XMLInput():reading a ScatteringPowerAtom",5)
         auto sc=make_ref<ScatteringPowerAtom>();
         sc->XMLInput(is,tag);
         if(mReuseScatteringPowers)
         {
            // Can we re-use a previous scattering power since we did not delete them ?
            for(auto pos= vold_scattpow.begin();
                pos!=vold_scattpow.end();++pos)
            {
               if((*pos)->GetSymbol() != sc->GetSymbol()) continue;
               if((*pos)->GetName() != sc->GetName()) continue;
               if((*pos)->GetFormalCharge() != sc->GetFormalCharge()) continue;
               if((*pos)->GetMaximumLikelihoodNbGhostAtom() != sc->GetMaximumLikelihoodNbGhostAtom()) continue;
               if((*pos)->GetMaximumLikelihoodPositionError() != sc->GetMaximumLikelihoodPositionError()) continue;
               if((*pos)->IsIsotropic() != sc->IsIsotropic()) continue;
               if(fabs((*pos)->GetBiso() - sc->GetBiso()) > 1e-4f) continue;
               if(!(*pos)->IsIsotropic())
               {
                  if(fabs((*pos)->GetBij(0) - sc->GetBij(0)) > 1e-4f) continue;
                  if(fabs((*pos)->GetBij(1) - sc->GetBij(1)) > 1e-4f) continue;
                  if(fabs((*pos)->GetBij(2) - sc->GetBij(2)) > 1e-4f) continue;
                  if(fabs((*pos)->GetBij(3) - sc->GetBij(3)) > 1e-4f) continue;
                  if(fabs((*pos)->GetBij(4) - sc->GetBij(4)) > 1e-4f) continue;
                  if(fabs((*pos)->GetBij(5) - sc->GetBij(5)) > 1e-4f) continue;
               }
               VFN_DEBUG_MESSAGE("Crystal::XMLInput(): reusing scattering power: "<<sc->GetName(),5);
               sc = *pos;
               vold_scattpow.erase(pos);
               break;
            }
         }
         this->AddScatteringPower(sc.get());
         VFN_DEBUG_EXIT("Crystal::XMLInput():reading a ScatteringPowerAtom",5)
         continue;
      }
      if("ScatteringPowerSphere"==tag.GetName())
      {
         VFN_DEBUG_ENTRY("Crystal::XMLInput():reading a ScatteringPowerSphere",5)
         VFN_DEBUG_MESSAGE("Crystal::XMLInput():reading a ScatteringPowerSphere",5)
         auto sc=make_ref<ScatteringPowerSphere>();
         sc->XMLInput(is,tag);
         this->AddScatteringPower(sc.get());
         VFN_DEBUG_EXIT("Crystal::XMLInput():reading a ScatteringPowerSphere",5)
         continue;
      }
      if("ZScatterer"==tag.GetName())
      {
         VFN_DEBUG_ENTRY("Crystal::XMLInput():reading a ZScatterer",5)
         VFN_DEBUG_MESSAGE("Crystal::XMLInput():reading a ZScatterer",5)
         auto z=make_ref<ZScatterer>("",*this);
         z->XMLInput(is,tag);
         this->AddScatterer(z.get());
         VFN_DEBUG_EXIT("Crystal::XMLInput():reading a ZScatterer",5)
         continue;
      }
      if("Molecule"==tag.GetName())
      {
         VFN_DEBUG_ENTRY("Crystal::XMLInput():reading a Molecule",5)
         VFN_DEBUG_MESSAGE("Crystal::XMLInput():reading a Molecule",5)
         auto z=make_ref<Molecule>(*this,"");
         z->XMLInput(is,tag);
         this->AddScatterer(z.get());
         VFN_DEBUG_EXIT("Crystal::XMLInput():reading a Molecule",5)
         continue;
      }
   }
   (*fpObjCrystInformUser)("XML: Finished loading Crystal:"+this->GetName());
}
////////////////////////////////////////////////////////////////////////
//
//    I/O Radiation
//
////////////////////////////////////////////////////////////////////////
void Radiation::XMLOutput(ostream &os,int indent)const
{
   VFN_DEBUG_ENTRY("Radiation::XMLOutput():"<<this->GetName(),5)
   XMLCrystTag tag("Radiation");
   if(WAVELENGTH_ALPHA12==this->GetWavelengthType())
      tag.AddAttribute("XRayTube",mXRayTubeName);
   for(int i=0;i<indent;i++) os << "  " ;
   os <<tag<<endl;
   indent++;

   mRadiationType.XMLOutput(os,indent);
   os<<endl;

   mWavelengthType.XMLOutput(os,indent);
   os<<endl;

   for(int i=0;i<indent;i++) os << "  " ;
   {
      XMLCrystTag tag2("LinearPolarRate");
      os << tag2<< mLinearPolarRate;
      tag2.SetIsEndTag(true);
      os << tag2<<endl;
   }

   switch(this->GetWavelengthType())
   {
      case WAVELENGTH_MONOCHROMATIC: this->GetPar(mWavelength.data()).XMLOutput(os,indent);break;
      case WAVELENGTH_ALPHA12:
      {
         this->GetPar(mWavelength.data()).XMLOutput(os,indent);
         os <<endl;
         this->GetPar("XRayTubeDeltaLambda").XMLOutput(os,indent);
         os <<endl;
         this->GetPar("XRayTubeAlpha2Alpha1Ratio").XMLOutput(os,indent);
         break;
      }
      case WAVELENGTH_TOF:break;
      default: throw ObjCrystException("This radiation is not implemented !!");
   }
   os<<endl;

   indent--;
   tag.SetIsEndTag(true);
   for(int i=0;i<indent;i++) os << "  " ;
   os <<tag;

   VFN_DEBUG_EXIT("Radiation::XMLOutput():"<<this->GetName(),5)
}

void Radiation::XMLInput(istream &is,const XMLCrystTag &tagg)
{
   VFN_DEBUG_ENTRY("Radiation::XMLInput():"<<this->GetName(),5)
   string scattPowName;
   for(unsigned int i=0;i<tagg.GetNbAttribute();i++)
   {
      if("XRayTube"==tagg.GetAttributeName(i))
         if(tagg.GetAttributeValue(i)!="") // Something went wrong !
            this->SetWavelength(tagg.GetAttributeValue(i));
   }

   while(true)
   {
      XMLCrystTag tag(is);
      if(("Radiation"==tag.GetName())&&tag.IsEndTag())
      {
         // This will force the update of the 'used' status of the alpha1/alpha2 and delta lambda parameters
         this->SetWavelengthType((WavelengthType) mWavelengthType.GetChoice());
         VFN_DEBUG_EXIT("Radiation::Exit():"<<this->GetName(),5)
         return;
      }
      if("Option"==tag.GetName())
      {
         for(unsigned int i=0;i<tag.GetNbAttribute();i++)
            if("Name"==tag.GetAttributeName(i))
            {
               if("Radiation"==tag.GetAttributeValue(i)) mRadiationType.XMLInput(is,tag);
               if("Spectrum"==tag.GetAttributeValue(i)) mWavelengthType.XMLInput(is,tag);
            }
      }
      if("LinearPolarRate"==tag.GetName())
      {
         is>>mLinearPolarRate;
         mClockLinearPolarRate.Click();
         XMLCrystTag junk(is);
      }
      if("XRayTubeDeltaLambda"==tag.GetName())
      {
         is>>mXRayTubeDeltaLambda;
         XMLCrystTag junk(is);
      }
      if("XRayTubeAlpha2Alpha1Ratio"==tag.GetName())
      {
         is>>mXRayTubeAlpha2Alpha1Ratio;
         XMLCrystTag junk(is);
      }
      if("Par"==tag.GetName())
      {
         for(unsigned int i=0;i<tag.GetNbAttribute();i++)
         {
            if("Name"==tag.GetAttributeName(i))
            {
               if("Wavelength"==tag.GetAttributeValue(i))
               {
                  this->GetPar(mWavelength.data()).XMLInput(is,tag);
                  break;
               }
               if("XRayTubeDeltaLambda"==tag.GetAttributeValue(i))
               {
                  this->GetPar("XRayTubeDeltaLambda").XMLInput(is,tag);
                  break;
               }
               if("XRayTubeAlpha2Alpha1Ratio"==tag.GetAttributeValue(i))
               {
                  this->GetPar("XRayTubeAlpha2Alpha1Ratio").XMLInput(is,tag);
                  break;
               }
            }
         }
         continue;
      }
   }
}
////////////////////////////////////////////////////////////////////////
//
//    I/O DiffractionDataSingleCrystal
//
////////////////////////////////////////////////////////////////////////
void DiffractionDataSingleCrystal::XMLOutput(ostream &os,int indent)const
{
   VFN_DEBUG_ENTRY("DiffractionDataSingleCrystal::XMLOutput():"<<this->GetName(),5)
   for(int i=0;i<indent;i++) os << "  " ;
   XMLCrystTag tag("DiffractionDataSingleCrystal");
   tag.AddAttribute("Name",mName);
   tag.AddAttribute("Crystal",this->GetCrystal().GetName());
   os <<tag<<endl;
   indent++;

   this->GetPar("Scale factor").XMLOutput(os,"Scale factor",indent);
   os <<endl;

   mRadiation->XMLOutput(os,indent);
   os <<endl;

   this->GetPar(&mGlobalBiso).XMLOutput(os,"globalBiso",indent);
   os <<endl;

   mGroupOption.XMLOutput(os,indent);
   os <<endl;

   for(int i=0;i<indent;i++) os << "  " ;
   XMLCrystTag tag2("MaxSinThetaOvLambda");
   os << tag2<< mMaxSinThetaOvLambda;
   tag2.SetIsEndTag(true);
   os << tag2<<endl<<endl;

   if(mGroupOption.GetChoice()!=2)
   {
      XMLCrystTag tag3("HKLIobsSigmaWeightList");
      for(int i=0;i<indent;i++) os << "  " ;
      os <<tag3<<endl;

      for(long j=0;j<this->GetNbRefl();j++)
      {
         for(int i=0;i<=indent;i++) os << "  " ;
         os << mIntH(j) <<" "
            << mIntK(j) <<" "
            << mIntL(j) <<" "
            << mObsIntensity(j) <<" "
            << mObsSigma(j) <<" "
            << mWeight(j) <<" "
            <<endl;
      }

      tag3.SetIsEndTag(true);
      for(int i=0;i<indent;i++) os << "  " ;
      os <<tag3<<endl;
   }
   else
   {
      XMLCrystTag tag3("HKLIobsSigmaWeightGROUPList");
      for(int i=0;i<indent;i++) os << "  " ;
      os <<tag3<<endl;

      long first=0;
      for(long j=0;j<mNbGroup;j++)
      {
         XMLCrystTag tag4("HKLGroup");
         {
            stringstream s;
            s<<mGroupIobs(j);
            tag4.AddAttribute("Iobs",s.str());
         }
         {
            stringstream s;
            s<<mGroupSigma(j);
            tag4.AddAttribute("IobsSigma",s.str());
         }
         {
            stringstream s;
            s<<mGroupWeight(j);
            tag4.AddAttribute("Weight",s.str());
         }
         for(int i=0;i<=indent;i++) os << "  " ;
         os<<tag4<<endl;
         for(long k=first;k<mGroupIndex(j);k++)
         {
            for(int i=0;i<=indent;i++) os << "  " ;
            os << mIntH(k) <<" "<< mIntK(k) <<" "<< mIntL(k) <<" "<<endl;
         }
         for(int i=0;i<=indent;i++) os << "  " ;
         tag4.SetIsEndTag(true);
         os<<tag4<<endl;
         first=mGroupIndex(j);
      }

      tag3.SetIsEndTag(true);
      for(int i=0;i<indent;i++) os << "  " ;
      os <<tag3<<endl;
   }

   indent--;
   tag.SetIsEndTag(true);
   for(int i=0;i<indent;i++) os << "  " ;
   os <<tag<<endl;
   VFN_DEBUG_EXIT("DiffractionDataSingleCrystal::XMLOutput():"<<this->GetName(),5)
}

void DiffractionDataSingleCrystal::XMLInput(istream &is,const XMLCrystTag &tagg)
{
   VFN_DEBUG_ENTRY("DiffractionDataSingleCrystal::XMLInput():"<<this->GetName(),5)
   ValidateXMLCrystalReference(is,tagg);
   for(unsigned int i=0;i<tagg.GetNbAttribute();i++)
   {
      if("Name"==tagg.GetAttributeName(i)) this->SetName(tagg.GetAttributeValue(i));
      if("Crystal"==tagg.GetAttributeName(i))
         this->SetCrystal(FindXMLCrystal(is,tagg.GetAttributeValue(i)));
   }
   while(true)
   {
      XMLCrystTag tag(is);
      if(("DiffractionDataSingleCrystal"==tag.GetName())&&tag.IsEndTag())
      {
         this->UpdateDisplay();
         VFN_DEBUG_EXIT("DiffractionDataSingleCrystal::XMLInput():"<<this->GetName(),5)
         return;
      }
      if("Option"==tag.GetName())
      {
         for(unsigned int i=0;i<tag.GetNbAttribute();i++)
            if("Name"==tag.GetAttributeName(i))
            {
               string name=tag.GetAttributeValue(i);
               if(name=="Twinning correction") name="Group Reflections";
               mOptionRegistry.GetObj(name).XMLInput(is,tag);
            }
         continue;
      }
      if("Par"==tag.GetName())
      {
         for(unsigned int i=0;i<tag.GetNbAttribute();i++)
         {
            if("Name"==tag.GetAttributeName(i))
            {
               if("Scale factor"==tag.GetAttributeValue(i))
               {
                  this->GetPar(&mScaleFactor).XMLInput(is,tag);
                  break;
               }
            }
         }
      }
      if("Radiation"==tag.GetName()) mRadiation->XMLInput(is,tag);
      if("MaxSinThetaOvLambda"==tag.GetName())
      {
         is>>mMaxSinThetaOvLambda;
         XMLCrystTag junk(is);
      }
      if("Par"==tag.GetName())
      {
         for(unsigned int i=0;i<tag.GetNbAttribute();i++)
         {
            if("Name"==tag.GetAttributeName(i))
            {
               if("globalBiso"==tag.GetAttributeValue(i))
               {
                  this->GetPar(&mGlobalBiso).XMLInput(is,tag);
                  break;
               }
            }
         }
      }
      if("HKLIobsSigmaWeightList"==tag.GetName())
      {
         long nbrefl=0;
         CrystVector_long h(100),k(100),l(100);
         CrystVector_REAL iobs(100),sigma(100),weight(100);
         while(HasNextListEntry(is,"HKLIobsSigmaWeightList"))
         {
            is >>h(nbrefl)>>k(nbrefl)>>l(nbrefl);
            iobs  (nbrefl)=InputFloat(is); if(ISNAN_OR_INF(iobs  (nbrefl))||(iobs  (nbrefl)<0)) iobs  (nbrefl)=1e-8;
            sigma (nbrefl)=InputFloat(is); if(ISNAN_OR_INF(sigma (nbrefl))||(sigma (nbrefl)<0)) sigma (nbrefl)=1e-8;
            weight(nbrefl)=InputFloat(is); if(ISNAN_OR_INF(weight(nbrefl))||(weight(nbrefl)<0)) weight(nbrefl)=1e-8;

            nbrefl++;
            if(nbrefl==iobs.numElements())
            {
               h.resizeAndPreserve(nbrefl+100);
               k.resizeAndPreserve(nbrefl+100);
               l.resizeAndPreserve(nbrefl+100);
               iobs.resizeAndPreserve(nbrefl+100);
               sigma.resizeAndPreserve(nbrefl+100);
               weight.resizeAndPreserve(nbrefl+100);
            }
         }
         XMLCrystTag junkEndTag(is);

         if(nbrefl==0)
         {// No reflections (e.g. saved before any data was imported)
            this->ClearHklIobs();
            continue;
         }

         h.resizeAndPreserve(nbrefl);
         k.resizeAndPreserve(nbrefl);
         l.resizeAndPreserve(nbrefl);
         iobs.resizeAndPreserve(nbrefl);
         sigma.resizeAndPreserve(nbrefl);
         weight.resizeAndPreserve(nbrefl);
         this->SetHklIobs(h,k,l,iobs,sigma);
         this->SetWeight(weight);
         this->SortReflectionBySinThetaOverLambda();
         this->CalcIcalc();
         this->FitScaleFactorForRw();
      }
      if("HKLIobsSigmaWeightGROUPList"==tag.GetName())
      {
         // Only count the reflections and groups in the object once all are read, so that
         // it remains valid if an exception is thrown
         mNbRefl=0;
         mNbGroup=0;
         long nbRefl=0,nbGroup=0;
         mH.resize(500);
         mK.resize(500);
         mL.resize(500);
         mObsIntensity.resize(500);
         mObsSigma.resize(500);
         mGroupIndex.resize(500);
         mGroupIobs.resize(500);
         mGroupSigma.resize(500);
         mGroupWeight.resize(500);
         while(true)
         {
            XMLCrystTag grouptag(is);
            if(!is.good())
               throw ObjCrystException("XMLInput(): unexpected end of file while reading: HKLIobsSigmaWeightGROUPList");
            if(grouptag.GetName()=="HKLIobsSigmaWeightGROUPList") break;
            if(grouptag.GetName()=="HKLGroup")
            {
               for(unsigned int i=0;i<grouptag.GetNbAttribute();++i)
               {
                  if(grouptag.GetAttributeName(i)=="Iobs")
                  {
                     stringstream sst;
                     sst<<grouptag.GetAttributeValue(i);
                     sst>>mGroupIobs(nbGroup);
                     continue;
                  }
                  if(grouptag.GetAttributeName(i)=="IobsSigma")
                  {
                     stringstream sst;
                     sst<<grouptag.GetAttributeValue(i);
                     sst>>mGroupSigma(nbGroup);
                     continue;
                  }
                  if(grouptag.GetAttributeName(i)=="Weight")
                  {
                     stringstream sst;
                     sst<<grouptag.GetAttributeValue(i);
                     sst>>mGroupWeight(nbGroup);
                     continue;
                  }
               }
               VFN_DEBUG_MESSAGE("Group #"<<nbGroup<<" ,Iobs="<<mGroupIobs(nbGroup)<<" ,Sigma="<<mGroupSigma(nbGroup)<<" ,Weight="<<mGroupWeight(nbGroup),2)
               const long nbRefl0=nbRefl;
               while(HasNextListEntry(is,"HKLGroup"))
               {
                  is >>mH(nbRefl)>>mK(nbRefl)>>mL(nbRefl);
                  VFN_DEBUG_MESSAGE("         "<<mH(nbRefl)<<" "<<mK(nbRefl)<<" "<<mL(nbRefl),2)
                  mGroupIndex(nbRefl)=nbGroup;
                  mObsIntensity(nbRefl)=0;
                  mObsSigma(nbRefl)=0;
                  nbRefl++;
                  if(nbRefl==mH.numElements())
                  {
                     mH.resizeAndPreserve(nbRefl+500);
                     mK.resizeAndPreserve(nbRefl+500);
                     mL.resizeAndPreserve(nbRefl+500);
                     mObsIntensity.resizeAndPreserve(nbRefl+500);
                     mObsSigma.resizeAndPreserve(nbRefl+500);
                     mGroupIndex.resizeAndPreserve(nbRefl+500);
                  }
               }
               XMLCrystTag junkEndTag(is);
               if(nbRefl==nbRefl0) continue;// Ignore a group without any reflection
               // As in ImportHklIobsGroup(), the last reflection has the intensity of the group
               mObsIntensity(nbRefl-1)=mGroupIobs(nbGroup);
               mObsSigma(nbRefl-1)=mGroupSigma(nbGroup);
               if(++nbGroup==mGroupIobs.numElements())
               {
                  mGroupIobs.resizeAndPreserve(nbGroup+500);
                  mGroupSigma.resizeAndPreserve(nbGroup+500);
                  mGroupWeight.resizeAndPreserve(nbGroup+500);
               }
            }
         }
         mNbRefl=nbRefl;
         mNbGroup=nbGroup;
         if(mNbRefl==0)
         {// No reflections: keep the grouping option available
            this->ClearHklIobs();
            continue;
         }
         // This must NOT be changed with this kind of data.
         mGroupOption.SetChoice(2);
         // So de-register the option so that it is hidden from the user's view
         mOptionRegistry.DeRegister(mGroupOption);
         mClockMaster.RemoveChild(mGroupOption.GetClock());
         mH.resizeAndPreserve(mNbRefl);
         mK.resizeAndPreserve(mNbRefl);
         mL.resizeAndPreserve(mNbRefl);
         mObsIntensity.resizeAndPreserve(mNbRefl);
         mObsSigma.resizeAndPreserve(mNbRefl);
         mWeight.resizeAndPreserve(mNbRefl);
         mGroupIndex.resizeAndPreserve(mNbRefl);

         mGroupIobs.resizeAndPreserve(mNbGroup);
         mGroupWeight.resizeAndPreserve(mNbGroup);
         mGroupSigma.resizeAndPreserve(mNbGroup);

         const REAL minIobs=mObsIntensity.max()*1e-6;
         for(long i=0;i<mNbRefl;i++)
            if(mObsIntensity(i)<minIobs) mWeight(i)=1./minIobs;
            else mWeight(i)=1./mObsIntensity(i);

         mHasObservedData=true;

         mMultiplicity.resize(mNbRefl);
         mMultiplicity=1;

         this->PrepareHKLarrays();
         this->SortReflectionBySinThetaOverLambda();
      }
   }
}
////////////////////////////////////////////////////////////////////////
//
//    I/O PowderPatternBackground
//
////////////////////////////////////////////////////////////////////////
void PowderPatternBackground::XMLOutput(ostream &os,int indent)const
{
   VFN_DEBUG_ENTRY("PowderPatternBackground::XMLOutput():"<<this->GetName(),5)
   for(int i=0;i<indent;i++) os << "  " ;
   XMLCrystTag tag("PowderPatternBackground");
   tag.AddAttribute("Name",this->GetName());
   os <<tag<<endl;
   indent++;

   mInterpolationModel.XMLOutput(os,indent);
   os<<endl;

   XMLCrystTag tag2("XIntensityList");
   for(int i=0;i<indent;i++) os << "  " ;
   os <<tag2<<endl;

   REAL scale=1.0;
   if(this->GetParentPowderPattern().GetRadiation().GetWavelengthType()!=WAVELENGTH_TOF)
      scale=RAD2DEG;

   for(long j=0;j<mBackgroundNbPoint;j++)
   {

      for(int i=0;i<=indent;i++) os << "  " ;
      os << mBackgroundInterpPointX(j)*scale <<" "
         << mBackgroundInterpPointIntensity(j) <<" "
         << !this->GetPar(mBackgroundInterpPointIntensity.data()+j).IsFixed()<<" "
         <<endl;
   }

   tag2.SetIsEndTag(true);
   for(int i=0;i<indent;i++) os << "  " ;
   os <<tag2<<endl;

   #ifdef USE_BACKGROUND_MAXLIKE_ERROR
   this->GetPar("ML Model Error").XMLOutput(os,"ML Model Error",indent);
   os <<endl;
   #endif

   indent--;
   tag.SetIsEndTag(true);
   for(int i=0;i<indent;i++) os << "  " ;
   os <<tag<<endl;
   VFN_DEBUG_EXIT("PowderPatternBackground::XMLOutput():"<<this->GetName(),5)
}

void PowderPatternBackground::XMLInput(istream &is,const XMLCrystTag &tagg)
{
   VFN_DEBUG_ENTRY("PowderPatternBackground::XMLInput():"<<this->GetName(),5)
   for(unsigned int i=0;i<tagg.GetNbAttribute();i++)
   {
      if("Name"==tagg.GetAttributeName(i)) this->SetName(tagg.GetAttributeValue(i));
      if("Interpolation"==tagg.GetAttributeName(i))
      {// Obsolete, but we must still read this
         if("Linear"==tagg.GetAttributeValue(i)) mInterpolationModel.SetChoice(0);
         if("Spline"==tagg.GetAttributeValue(i)) mInterpolationModel.SetChoice(1);
      }
   }
   while(true)
   {
      XMLCrystTag tag(is);
      if(("PowderPatternBackground"==tag.GetName())&&tag.IsEndTag())
      {
         this->UpdateDisplay();
         VFN_DEBUG_EXIT("PowderPatternBackground::Exit():"<<this->GetName(),5)
         return;
      }
      if(("TThetaIntensityList"==tag.GetName())||("XIntensityList"==tag.GetName()))
      {
         long nbPoint=0;
         CrystVector_REAL bckgd2Theta(100);
         CrystVector_REAL bckgd(100);
         CrystVector_bool fix(100);
         while(HasNextListEntry(is,tag.GetName()))
         {
            VFN_DEBUG_MESSAGE("PowderPatternBackground::XMLInput():"<<mBackgroundNbPoint,1)
            is >>bckgd2Theta(nbPoint)
               >>bckgd(nbPoint)
               >>fix(nbPoint);
            nbPoint++;
            if(nbPoint==bckgd2Theta.numElements())
            {
               bckgd2Theta.resizeAndPreserve(nbPoint+100);
               bckgd.resizeAndPreserve(nbPoint+100);
               fix.resizeAndPreserve(nbPoint+100);
            }
         }
         if(nbPoint==0)
         {// No background points, which SetInterpPoints() does not accept
            mBackgroundNbPoint=0;
            mBackgroundInterpPointX.resize(0);
            mBackgroundInterpPointIntensity.resize(0);
            this->InitRefParList();
            mClockBackgroundPoint.Click();
            XMLCrystTag junkEndTag(is);
            continue;
         }
         bckgd2Theta.resizeAndPreserve(nbPoint);
         bckgd.resizeAndPreserve(nbPoint);
         if(this->GetParentPowderPattern().GetRadiation().GetWavelengthType()!=WAVELENGTH_TOF)
            bckgd2Theta*= DEG2RAD;
         this->SetInterpPoints(bckgd2Theta,bckgd);
         //read closing tag
         XMLCrystTag junkEndTag(is);
      }
      if("Par"==tag.GetName())
      {
         for(unsigned int i=0;i<tag.GetNbAttribute();i++)
         {
            if("Name"==tag.GetAttributeName(i))
            {
               if("ML Model Error"==tag.GetAttributeValue(i))
               {
                  #ifdef USE_BACKGROUND_MAXLIKE_ERROR
                  this->GetPar("ML Model Error").XMLInput(is,tag);
                  break;
                  #endif
               }
            }
         }
      }
      if("Option"==tag.GetName())
      {
         for(unsigned int i=0;i<tag.GetNbAttribute();i++)
            if("Name"==tag.GetAttributeName(i))
               mOptionRegistry.GetObj(tag.GetAttributeValue(i)).XMLInput(is,tag);
         continue;
      }
   }
}
////////////////////////////////////////////////////////////////////////
//
//    I/O PowderPatternBackgroundHist
//
////////////////////////////////////////////////////////////////////////
void PowderPatternBackgroundHist::XMLOutput(ostream &os,int indent)const
{
   for(int i=0;i<indent;i++) os << "  ";
   XMLCrystTag tag("PowderPatternBackgroundHist");
   tag.AddAttribute("Name",this->GetName());
   os <<tag<<endl;
   indent++;

   this->GetPar("Scale").XMLOutput(os,"Scale",indent);
   os <<endl;

   XMLCrystTag tag2("HistogramList");
   for(int i=0;i<indent;i++) os << "  ";
   os <<tag2<<endl;
   for(long j=0;j<mHistogram.numElements();j++)
   {
      for(int i=0;i<=indent;i++) os << "  ";
      os << mHistogram(j) <<endl;
   }
   tag2.SetIsEndTag(true);
   for(int i=0;i<indent;i++) os << "  ";
   os <<tag2<<endl;

   indent--;
   tag.SetIsEndTag(true);
   for(int i=0;i<indent;i++) os << "  ";
   os <<tag<<endl;
}

void PowderPatternBackgroundHist::XMLInput(istream &is,const XMLCrystTag &tagg)
{
   for(unsigned int i=0;i<tagg.GetNbAttribute();i++)
      if("Name"==tagg.GetAttributeName(i)) this->SetName(tagg.GetAttributeValue(i));

   while(true)
   {
      XMLCrystTag tag(is);
      if(("PowderPatternBackgroundHist"==tag.GetName())&&tag.IsEndTag())
      {
         this->UpdateDisplay();
         return;
      }
      if("HistogramList"==tag.GetName())
      {
         long nb=0;
         CrystVector_REAL hist(1000);
         while(HasNextListEntry(is,"HistogramList"))
         {
            is >> hist(nb);
            nb++;
            if(nb==hist.numElements()) hist.resizeAndPreserve(nb+1000);
         }
         hist.resizeAndPreserve(nb);
         this->SetHistogram(hist);
         XMLCrystTag junkEndTag(is);
      }
      if("Par"==tag.GetName())
      {
         for(unsigned int i=0;i<tag.GetNbAttribute();i++)
            if("Name"==tag.GetAttributeName(i))
               if("Scale"==tag.GetAttributeValue(i))
                  this->GetPar("Scale").XMLInput(is,tag);
      }
   }
}

////////////////////////////////////////////////////////////////////////
//
//    I/O PowderPatternDiffraction
//
////////////////////////////////////////////////////////////////////////
void PowderPatternDiffraction::XMLOutput(ostream &os,int indent)const
{
   VFN_DEBUG_ENTRY("PowderPatternDiffraction::XMLOutput():"<<this->GetName(),5)
   for(int i=0;i<indent;i++) os << "  " ;
   XMLCrystTag tag("PowderPatternCrystal");
   tag.AddAttribute("Name",this->GetName());
   tag.AddAttribute("Crystal",this->GetCrystal().GetName());
   {
      stringstream ss;
      ss<<this->IsIgnoringImagScattFact();
      tag.AddAttribute("IgnoreImagScattFact",ss.str());
   }
   os <<tag<<endl;
   indent++;

   if(mFreezeLatticePar)
   {
      XMLCrystTag t("FrozenLatticePar");
      t.AddAttribute("a", (boost::format("%f")%mFrozenLatticePar(0)).str() );
      t.AddAttribute("b", (boost::format("%f")%mFrozenLatticePar(1)).str() );
      t.AddAttribute("c", (boost::format("%f")%mFrozenLatticePar(2)).str() );
      t.AddAttribute("alpha", (boost::format("%f")%(mFrozenLatticePar(3)*180/M_PI)).str() );
      t.AddAttribute("beta" , (boost::format("%f")%(mFrozenLatticePar(4)*180/M_PI)).str() );
      t.AddAttribute("gamma", (boost::format("%f")%(mFrozenLatticePar(5)*180/M_PI)).str() );
      t.SetIsEmptyTag(true);
      for(int i=0;i<indent;i++) os << "  " ;
      os<<t<<endl;
   }

   mpReflectionProfile->XMLOutput(os,indent);

   this->GetPar(&mGlobalBiso).XMLOutput(os,"globalBiso",indent);
   this->GetPar(&m2ThetaPhaseFlatDetDispRatio).XMLOutput(os,"2ThetaFlatDetDispRatioPhase",indent);
   os <<endl;

   if(mCorrTextureMarchDollase->GetNbPhase()>0)
   {
      mCorrTextureMarchDollase->XMLOutput(os,indent);
   }

   mCorrTextureEllipsoid->XMLOutput(os,indent);

   #if 0
   if(mFhklObsSq.numElements()>0)
   {
      XMLCrystTag tag2("FhklObsSq");
      for(int i=0;i<indent;i++) os << "  " ;
      os <<tag2<<endl;

      for(long j=0;j<this->GetNbRefl();j++)
      {
         for(int i=0;i<=indent;i++) os << "  " ;
         os << mIntH(j) <<" "
            << mIntK(j) <<" "
            << mIntL(j) <<" "
            << mFhklObsSq(j) <<endl;
      }

      tag2.SetIsEndTag(true);
      for(int i=0;i<indent;i++) os << "  " ;
      os <<tag2<<endl;
   }
   #else
   if(mpLeBailData) mpLeBailData->XMLOutput(os,indent);
   #endif

   indent--;
   tag.SetIsEndTag(true);
   for(int i=0;i<indent;i++) os << "  " ;
   os <<tag<<endl;
   VFN_DEBUG_EXIT("PowderPatternDiffraction::XMLOutput():"<<this->GetName(),5)
}

void PowderPatternDiffraction::XMLInput(istream &is,const XMLCrystTag &tagg)
{
   VFN_DEBUG_ENTRY("PowderPatternDiffraction::XMLInput():"<<this->GetName(),5)
   ValidateXMLCrystalReference(is,tagg);
   for(unsigned int i=0;i<tagg.GetNbAttribute();i++)
   {
      if("Name"==tagg.GetAttributeName(i)) this->SetName(tagg.GetAttributeValue(i));
      if("Crystal"==tagg.GetAttributeName(i))
         this->SetCrystal(FindXMLCrystal(is,tagg.GetAttributeValue(i)));
      if("NeedLorentzCorr"==tagg.GetAttributeName(i))
      {
         stringstream ss(tagg.GetAttributeValue(i));
         bool b;
         ss>>b;
         //mNeedLorentzCorr=b;
         //mClockLorentzPolarSlitCorrPar.Reset();
      }
      if("NeedPolarCorr"==tagg.GetAttributeName(i))
      {
         stringstream ss(tagg.GetAttributeValue(i));
         bool b;
         ss>>b;
         //mNeedPolarCorr=b;
         //mClockLorentzPolarSlitCorrPar.Reset();
      }
      if("Polar_AFactor"==tagg.GetAttributeName(i))
      {
         stringstream ss(tagg.GetAttributeValue(i));
         float b;
         ss>>b;
         //mPolarAfactor=b;
         //mClockLorentzPolarSlitCorrPar.Reset();
      }
      if("NeedSlitApertureCorr"==tagg.GetAttributeName(i))
      {
         stringstream ss(tagg.GetAttributeValue(i));
         bool b;
         ss>>b;
         //mNeedSlitApertureCorr=b;
         //mClockLorentzPolarSlitCorrPar.Reset();
      }
      if("IgnoreImagScattFact"==tagg.GetAttributeName(i))
      {
         stringstream ss(tagg.GetAttributeValue(i));
         bool b;
         ss>>b;
         this->SetIsIgnoringImagScattFact(b);
         mClockLorentzPolarSlitCorrPar.Reset();
      }
   }
   while(true)
   {
      XMLCrystTag tag(is);
      if(("PowderPatternCrystal"==tag.GetName())&&tag.IsEndTag())
      {
         this->UpdateDisplay();
         VFN_DEBUG_EXIT("PowderPatternDiffraction::Exit():"<<this->GetName(),5)
         return;
      }
      if("Par"==tag.GetName())
      {
         for(unsigned int i=0;i<tag.GetNbAttribute();i++)
         {
            if("Name"==tag.GetAttributeName(i))
            {
               if("globalBiso"==tag.GetAttributeValue(i))
               {
                  this->GetPar(&mGlobalBiso).XMLInput(is,tag);
                  break;
               }
               if("2ThetaFlatDetDispRatioPhase"==tag.GetAttributeValue(i))
               {
                  this->GetPar(&m2ThetaPhaseFlatDetDispRatio).XMLInput(is,tag);
                  break;
               }
               if("U"==tag.GetAttributeValue(i))
               {
                  mpReflectionProfile->GetPar("U").XMLInput(is,tag);
                  break;
               }
               if("V"==tag.GetAttributeValue(i))
               {
                  mpReflectionProfile->GetPar("V").XMLInput(is,tag);
                  break;
               }
               if("W"==tag.GetAttributeValue(i))
               {
                  mpReflectionProfile->GetPar("W").XMLInput(is,tag);
                  break;
               }
               if("Eta0"==tag.GetAttributeValue(i))
               {
                  mpReflectionProfile->GetPar("Eta0").XMLInput(is,tag);
                  break;
               }
               if("Eta1"==tag.GetAttributeValue(i))
               {
                  mpReflectionProfile->GetPar("Eta1").XMLInput(is,tag);
                  break;
               }
               if("W0"==tag.GetAttributeValue(i))
               {
                  //:TODO: mpReflectionProfile->GetPar("Eta0").XMLInput(is,tag);
                  break;
               }
               if("W1"==tag.GetAttributeValue(i))
               {
                  //:TODO: mpReflectionProfile->GetPar("Eta1").XMLInput(is,tag);
                  break;
               }
               if("W2"==tag.GetAttributeValue(i))
               {
                  //:TODO: mpReflectionProfile->GetPar("Eta2").XMLInput(is,tag);
                  break;
               }
            }
         }
         continue;
      }
      if("Option"==tag.GetName())
      {
         for(unsigned int i=0;i<tag.GetNbAttribute();i++)
         {
            if("Name"==tag.GetAttributeName(i))
            {
               if("Profile Type"!=tag.GetAttributeValue(i))
                  mOptionRegistry.GetObj(tag.GetAttributeValue(i)).XMLInput(is,tag);
            }
         }
         continue;
      }
      if("TextureMarchDollase"==tag.GetName())
      {
         mCorrTextureMarchDollase->XMLInput(is,tag);
         continue;
      }
      if("TextureEllipsoid"==tag.GetName())
      {
         mCorrTextureEllipsoid->XMLInput(is,tag);
         continue;
      }
      if("ReflectionProfilePseudoVoigt"==tag.GetName())
      {
         if(mpReflectionProfile->GetClassName()!="ReflectionProfilePseudoVoigt")
            this->SetProfile(new ReflectionProfilePseudoVoigt);
         mpReflectionProfile->XMLInput(is,tag);
         continue;
      }
      if("ReflectionProfilePseudoVoigtTCH"==tag.GetName())
      {
         if(mpReflectionProfile->GetClassName()!="ReflectionProfilePseudoVoigtTCH")
            this->SetProfile(new ReflectionProfilePseudoVoigtTCH);
         mpReflectionProfile->XMLInput(is,tag);
         continue;
      }
      if("ReflectionProfilePseudoVoigtAnisotropic"==tag.GetName())
      {
         if(mpReflectionProfile->GetClassName()!="ReflectionProfilePseudoVoigtAnisotropic")
            this->SetProfile(new ReflectionProfilePseudoVoigtAnisotropic);
         mpReflectionProfile->XMLInput(is,tag);
         continue;
      }
      if("ReflectionProfileDoubleExponentialPseudoVoigt"==tag.GetName())
      {
         if(mpReflectionProfile->GetClassName()!="ReflectionProfileDoubleExponentialPseudoVoigt")
            this->SetProfile(new ReflectionProfileDoubleExponentialPseudoVoigt(this->GetCrystal()));
         mpReflectionProfile->XMLInput(is,tag);
         continue;
      }
      if("FhklObsSq"==tag.GetName())
      {// old-style extracted data
         long nbrefl=0;
         CrystVector_REAL iobs(100),sigma;
         CrystVector_long h(100),k(100),l(100);
         mFhklObsSq.resize(100);
         while(HasNextListEntry(is,"FhklObsSq"))
         {
            is >>h(nbrefl)>>k(nbrefl)>>l(nbrefl)>>iobs(nbrefl);
            nbrefl++;
            if(nbrefl==h.numElements())
            {
               h.resizeAndPreserve(nbrefl+100);
               k.resizeAndPreserve(nbrefl+100);
               l.resizeAndPreserve(nbrefl+100);
               iobs.resizeAndPreserve(nbrefl+100);
            }
         }
         XMLCrystTag junkEndTag(is);
         if(nbrefl==0)
         {// No extracted data
            mFhklObsSq.resize(0);
            continue;
         }
         h.resizeAndPreserve(nbrefl);
         k.resizeAndPreserve(nbrefl);
         l.resizeAndPreserve(nbrefl);
         iobs.resizeAndPreserve(nbrefl);
         sigma.resizeAndPreserve(nbrefl);
         sigma=1;

         if(!mpLeBailData)  mpLeBailData=make_ref<DiffractionDataSingleCrystal>(this->GetCrystal(),false);

         mpLeBailData->SetHklIobs(h,k,l,iobs,sigma);
         mpLeBailData->SetWavelength(this->GetRadiation().GetWavelength()(0));
         mpLeBailData->SetRadiationType(this->GetRadiation().GetRadiationType());

         // Estimate resolution
         const REAL min=iobs.max()*1e-6;
         unsigned long iresol=0;
         for(long i=0;i<nbrefl;++i) if(iobs(i)>min) iresol=i;
         char buf[200];
         sprintf(buf,"LeBail (d=%4.2fA?):",1/(2*abs(mpLeBailData->GetSinThetaOverLambda()(iresol))+1e-6));
         mpLeBailData->SetName(string(buf)+this->GetCrystal().GetName());
         //mpLeBailData->SetName(string("LeBail (resol=?):")+this->GetCrystal().GetName());
      }
      if("DiffractionDataSingleCrystal"==tag.GetName())
      {// Le Bail data
         if(!mpLeBailData) mpLeBailData=make_ref<DiffractionDataSingleCrystal>(this->GetCrystal(),false);
         mpLeBailData->XMLInput(is,tag);
      }
      if("FrozenLatticePar"==tag.GetName())
      {
         this->FreezeLatticePar(true);
         for(unsigned int i=0;i<tag.GetNbAttribute();i++)
         {
            if("a"==tag.GetAttributeName(i))
            {
               stringstream ss(tag.GetAttributeValue(i));
               //ss.imbue(std::locale::classic());
               float v;
               ss>>v;
               this->SetFrozenLatticePar(0,v);
            }
            if("b"==tag.GetAttributeName(i))
            {
               stringstream ss(tag.GetAttributeValue(i));
               //ss.imbue(std::locale::classic());
               float v;
               ss>>v;
               this->SetFrozenLatticePar(1,v);
            }
            if("c"==tag.GetAttributeName(i))
            {
               stringstream ss(tag.GetAttributeValue(i));
               //ss.imbue(std::locale::classic());
               float v;
               ss>>v;
               this->SetFrozenLatticePar(2,v);
            }
            if("alpha"==tag.GetAttributeName(i))
            {
               stringstream ss(tag.GetAttributeValue(i));
               //ss.imbue(std::locale::classic());
               float v;
               ss>>v;
               this->SetFrozenLatticePar(3,v*M_PI/180);
            }
            if("beta"==tag.GetAttributeName(i))
            {
               stringstream ss(tag.GetAttributeValue(i));
               //ss.imbue(std::locale::classic());
               float v;
               ss>>v;
               this->SetFrozenLatticePar(4,v*M_PI/180);
            }
            if("gamma"==tag.GetAttributeName(i))
            {
               stringstream ss(tag.GetAttributeValue(i));
               //ss.imbue(std::locale::classic());
               float v;
               ss>>v;
               this->SetFrozenLatticePar(5,v*M_PI/180);
            }
         }
      }
   }
}
////////////////////////////////////////////////////////////////////////
//
//    I/O PowderPattern
//
////////////////////////////////////////////////////////////////////////
void PowderPattern::XMLOutput(ostream &os,int indent)const
{
   VFN_DEBUG_ENTRY("PowderPattern::XMLOutput():"<<this->GetName(),5)
   for(int i=0;i<indent;i++) os << "  " ;
   XMLCrystTag tag("PowderPattern");
   tag.AddAttribute("Name",mName);
   os <<tag<<endl;
   indent++;

   this->GetPar(&mXZero).XMLOutput(os,"Zero",indent);
   os <<endl;
   if(this->GetRadiation().GetWavelengthType()==WAVELENGTH_TOF)
   {
      this->GetPar(&mDIFC).XMLOutput(os,"TOF-DIFC",indent);
      os <<endl;

      this->GetPar(&mDIFA).XMLOutput(os,"TOF-DIFA",indent);
      os <<endl;
   }
   else
   {
      this->GetPar(&m2ThetaDisplacement).XMLOutput(os,"2ThetaDisplacement",indent);
      os <<endl;

      this->GetPar(&m2ThetaTransparency).XMLOutput(os,"2ThetaTransparency",indent);
      os <<endl;

      this->GetPar(&m2ThetaFlatDetDispRatio).XMLOutput(os,"2ThetaFlatDetDispRatio",indent);
      os <<endl;
   }
   if(mMuR>0)
   {
      this->GetPar(&mMuR).XMLOutput(os,"MuR",indent);
      os <<endl;
   }

   for(unsigned int i=0;i<this->GetNbOption();i++)
   {
      this->GetOption(i).XMLOutput(os,indent);
      os <<endl<<endl;
   }

   mRadiation->XMLOutput(os,indent);
   os <<endl;
   {
      for(int i=0;i<indent;i++) os << "  " ;
      XMLCrystTag tag2("MaxSinThetaOvLambda");
      os << tag2<< mMaxSinThetaOvLambda;
      tag2.SetIsEndTag(true);
      os << tag2<<endl<<endl;
   }

   for(int j=0;j<mPowderPatternComponentRegistry.GetNb();j++)
   {
      mPowderPatternComponentRegistry.GetObj(j).XMLOutput(os,indent);
      XMLCrystTag tagg("PowderPatternComponent",false,true);
      {
         stringstream ss;
         ss<<this->GetScaleFactor(j);
         tagg.AddAttribute("Scale",ss.str());
      }
      tagg.AddAttribute("Name",mPowderPatternComponentRegistry.GetObj(j).GetName());
      os<<endl;
      for(int i=0;i<indent;i++) os << "  " ;
      os<<tagg<<endl<<endl;
   }
   XMLCrystTag tag2("XIobsSigmaWeightList");
      for(int i=0;i<indent;i++) os << "  " ;
      os<<tag2<<endl;

      REAL scale=1.0;
      if(this->GetRadiation().GetWavelengthType()!=WAVELENGTH_TOF)
         scale=RAD2DEG;

      for(unsigned long j=0;j<this->GetNbPoint();j++)
      {
         for(int i=0;i<=indent;i++) os << "  " ;
         os << scale*mX(j) <<" "
            << mPowderPatternObs(j) <<" "
            << mPowderPatternObsSigma(j) <<" "
            << mPowderPatternWeight(j) <<" "
            <<endl;
      }
      tag2.SetIsEndTag(true);
      for(int i=0;i<indent;i++) os << "  " ;
      os<<tag2<<endl;

   for(int j=0;j<mExcludedRegionMinX.numElements();j++)
   {
      XMLCrystTag tag3("ExcludeX");
      for(int i=0;i<indent;i++) os << "  " ;
      if(this->GetRadiation().GetWavelengthType()==WAVELENGTH_TOF)
      {
         os << tag3
            << mExcludedRegionMinX(j) <<" "
            << mExcludedRegionMaxX(j) ;
      }
      else
      {
         os << tag3
            << mExcludedRegionMinX(j)*RAD2DEG <<" "
            << mExcludedRegionMaxX(j)*RAD2DEG ;
      }
      tag3.SetIsEndTag(true);
      os<<tag3<<endl;
   }


   indent--;
   tag.SetIsEndTag(true);
   for(int i=0;i<indent;i++) os << "  " ;
   os <<tag<<endl;
   VFN_DEBUG_EXIT("PowderPattern::XMLOutput():"<<this->GetName(),5)
}

void PowderPattern::XMLInput(istream &is,const XMLCrystTag &tagg)
{
   VFN_DEBUG_ENTRY("PowderPattern::XMLInput():"<<this->GetName(),5)
   for(unsigned int i=0;i<tagg.GetNbAttribute();i++)
   {
      if("Name"==tagg.GetAttributeName(i)) this->SetName(tagg.GetAttributeValue(i));
   }
   // XML writes each component definition followed by ordered scale entries.
   // Keep definitions local and alive even before they have a scale entry.
   std::vector<ref<PowderPatternComponent>> definitions;
   std::vector<std::pair<ref<PowderPatternComponent>,REAL>> components;
   while(true)
   {
      XMLCrystTag tag(is);
      if(("PowderPattern"==tag.GetName())&&tag.IsEndTag())
      {
         while(this->GetNbPowderPatternComponent())
         {
            const int i=this->GetNbPowderPatternComponent()-1;
            this->UnlinkPowderPatternComponent(this->GetPowderPatternComponent(i),i);
         }
         for(const auto &entry:components)
         {
            this->AddPowderPatternComponent(*entry.first);
            this->SetScaleFactor(*entry.first,entry.second);
         }
         this->UpdateDisplay();
         VFN_DEBUG_EXIT("PowderPattern::Exit():"<<this->GetName(),5)
         return;
      }
      if("Radiation"==tag.GetName()) mRadiation->XMLInput(is,tag);
      if("MaxSinThetaOvLambda"==tag.GetName())
      {
         is>>mMaxSinThetaOvLambda;
         XMLCrystTag junk(is);
      }
      if("Par"==tag.GetName())
      {
         for(unsigned int i=0;i<tag.GetNbAttribute();i++)
         {
            if("Name"==tag.GetAttributeName(i))
            {
               if(("2ThetaZero"==tag.GetAttributeValue(i)) ||("Zero"==tag.GetAttributeValue(i)))
               {
                  this->GetPar(&mXZero).XMLInput(is,tag);
                  break;
               }
               if("2ThetaDisplacement"==tag.GetAttributeValue(i))
               {
                  this->GetPar(&m2ThetaDisplacement).XMLInput(is,tag);
                  break;
               }
               if("2ThetaTransparency"==tag.GetAttributeValue(i))
               {
                  this->GetPar(&m2ThetaTransparency).XMLInput(is,tag);
                  break;
               }
               if("2ThetaFlatDetDispRatio"==tag.GetAttributeValue(i))
               {
                  this->GetPar(&m2ThetaFlatDetDispRatio).XMLInput(is,tag);
                  break;
               }
               if("TOF-DIFC"==tag.GetAttributeValue(i))
               {
                  this->GetPar(&mDIFC).XMLInput(is,tag);
                  break;
               }
               if("TOF-DIFA"==tag.GetAttributeValue(i))
               {
                  this->GetPar(&mDIFA).XMLInput(is,tag);
                  break;
               }
               if("MuR"==tag.GetAttributeValue(i))
               {
                  this->GetPar(&mMuR).XMLInput(is,tag);
                  break;
               }
            }
         }
         continue;
      }
      if("Option"==tag.GetName())
      {
         for(unsigned int i=0;i<tag.GetNbAttribute();i++)
            if("Name"==tag.GetAttributeName(i))
               mOptionRegistry.GetObj(tag.GetAttributeValue(i)).XMLInput(is,tag);
         continue;
      }
      if("PowderPatternBackground"==tag.GetName())
      {
         auto comp=make_ref<PowderPatternBackground>();
         comp->SetParentPowderPattern(*this);
         comp->XMLInput(is,tag);
         definitions.emplace_back(std::move(comp));
         continue;
      }
      if("PowderPatternBackgroundHist"==tag.GetName())
      {
         auto comp=make_ref<PowderPatternBackgroundHist>();
         comp->SetParentPowderPattern(*this);
         comp->XMLInput(is,tag);
         definitions.emplace_back(std::move(comp));
         continue;
      }
      if("PowderPatternCrystal"==tag.GetName())
      {
         auto comp=make_ref<PowderPatternDiffraction>();
         comp->SetParentPowderPattern(*this);
         comp->XMLInput(is,tag);
         definitions.emplace_back(std::move(comp));
         continue;
      }
      if("PowderPatternComponent"==tag.GetName())
      {
         REAL scale=1.0;
         string name;
         for(unsigned int i=0;i<tag.GetNbAttribute();i++)
         {
            if("Scale"==tag.GetAttributeName(i))
            {
               stringstream ss(tag.GetAttributeValue(i));
               ss>>scale;
               continue;
            }
            if("Name"==tag.GetAttributeName(i)) name=tag.GetAttributeValue(i);
         }
         const auto component=std::find_if(definitions.begin(),definitions.end(),
            [&name](const ref<PowderPatternComponent> &definition)
            {
               return definition && definition->GetName()==name;
            });
         if(component==definitions.end())
            throw ObjCrystException("Missing powder pattern component definition: "+name);
         components.emplace_back(std::move(*component),scale);
         VFN_DEBUG_MESSAGE("->Adding Component :"<<name<<"with scale="<<scale,8);
         continue;
      }
      if("ExcludeX"==tag.GetName())
      {
         float min,max;
         is>>min>>max;
         if(this->GetRadiation().GetWavelengthType()==WAVELENGTH_TOF)
            this->AddExcludedRegion(min,max);
         else this->AddExcludedRegion(min*DEG2RAD,max*DEG2RAD);
         XMLCrystTag end(is);
         continue;
      }
      if("IobsSigmaWeightList"==tag.GetName())
      {
         // Old version, just for 2theta-intensity pattern (no TOF)
         VFN_DEBUG_ENTRY("Loading Iobs-Sigma-Weight List...",8);
         REAL min,step;
         for(unsigned int i=0;i<tag.GetNbAttribute();i++)
         {
            if("TThetaMin"==tag.GetAttributeName(i))
            {
               stringstream ss(tag.GetAttributeValue(i));
               ss>>min;
               VFN_DEBUG_MESSAGE("2Theta min="<<min,8);
               min*=DEG2RAD;
            }
            if("TThetaStep"==tag.GetAttributeName(i))
            {
               stringstream ss(tag.GetAttributeValue(i));
               ss>>step;
               VFN_DEBUG_MESSAGE("2Theta step="<<step<<tag.GetAttributeValue(i),8);
               step*=DEG2RAD;
            }
         }
         if(!HasNextListEntry(is,"IobsSigmaWeightList"))
         {
            cout <<"PowderPattern::XMLInput(): no data point in the powder pattern !"<<endl;
            XMLCrystTag junk(is);
            VFN_DEBUG_EXIT("Loading Iobs-Sigma-Weight List...",8);
            continue;
         }
         mNbPoint=0;
         unsigned long nbPoint=0;// The object must remain valid if an exception is thrown
         mPowderPatternObs.resize(500);
         mPowderPatternObsSigma.resize(500);
         mPowderPatternWeight.resize(500);
         while(HasNextListEntry(is,"IobsSigmaWeightList"))
         {
            is >>mPowderPatternObs(nbPoint)
               >>mPowderPatternObsSigma(nbPoint)
               >>mPowderPatternWeight(nbPoint);
            nbPoint++;
            VFN_DEBUG_MESSAGE("Point #"<<nbPoint,5);
            if(nbPoint==(unsigned long)mPowderPatternObs.numElements())
            {
               mPowderPatternObs.resizeAndPreserve(nbPoint+500);
               mPowderPatternObsSigma.resizeAndPreserve(nbPoint+500);
               mPowderPatternWeight.resizeAndPreserve(nbPoint+500);
            }
         }
         this->SetPowderPatternPar(min,step,nbPoint);
         mClockPowderPatternPar.Click();

         XMLCrystTag junk(is);
         VFN_DEBUG_EXIT("Loading Iobs-Sigma-Weight List...",8);
         continue;
      }
      if("XIobsSigmaWeightList"==tag.GetName())
      {
         VFN_DEBUG_ENTRY("Loading X-Iobs-Sigma-Weight List...",8);
         if(!HasNextListEntry(is,"XIobsSigmaWeightList"))
         {
            cout <<"PowderPattern::XMLInput(): no data point in the powder pattern !"<<endl;
            XMLCrystTag junk(is);
            VFN_DEBUG_EXIT("Loading Iobs-Sigma-Weight List...",8);
            continue;
         }
         mNbPoint=0;
         mX.resize(500);
         mPowderPatternObs.resize(500);
         mPowderPatternObsSigma.resize(500);
         mPowderPatternWeight.resize(500);
         while(HasNextListEntry(is,"XIobsSigmaWeightList"))
         {
            is >>mX(mNbPoint)
               >>mPowderPatternObs(mNbPoint)
               >>mPowderPatternObsSigma(mNbPoint)
               >>mPowderPatternWeight(mNbPoint);
            mNbPoint++;
            VFN_DEBUG_MESSAGE("Point #"<<mNbPoint,5);
            if(mNbPoint==(unsigned long)mPowderPatternObs.numElements())
            {
               mX.resizeAndPreserve(mNbPoint+500);
               mPowderPatternObs.resizeAndPreserve(mNbPoint+500);
               mPowderPatternObsSigma.resizeAndPreserve(mNbPoint+500);
               mPowderPatternWeight.resizeAndPreserve(mNbPoint+500);
            }
         }
         mX.resizeAndPreserve(mNbPoint);
         if(this->GetRadiation().GetWavelengthType()!=WAVELENGTH_TOF)
            mX*=DEG2RAD;
         this->SetPowderPatternX(mX);

         XMLCrystTag junk(is);
         VFN_DEBUG_EXIT("Loading X-Iobs-Sigma-Weight List...",8);
         continue;
      }
   }
}
} //namespace
