#ifndef OBJCRYST_XML_LOAD_CONTEXT_H
#define OBJCRYST_XML_LOAD_CONTEXT_H

#include <iosfwd>
#include <string>

namespace ObjCryst
{
class RefinableObj;

namespace detail
{
// The legacy exception reporter must not serialize partially read roots.
extern thread_local bool readingOwnedXMLDocument;

// Returns nullptr for a legacy reader. An owned load throws on a missing or
// ambiguous reference.
RefinableObj *FindXMLReferencedRoot(std::istream &is, const std::string &name,
                                   const std::string &type);
}
}

#endif
