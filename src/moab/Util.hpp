/**
 * MOAB, a Mesh-Oriented datABase, is a software component for creating,
 * storing and accessing finite element mesh data.
 *
 * Copyright 2004 Sandia Corporation.  Under the terms of Contract
 * DE-AC04-94AL85000 with Sandia Corporation, the U.S. Government
 * retains certain rights in this software.
 *
 * This library is free software; you can redistribute it and/or
 * modify it under the terms of the GNU Lesser General Public
 * License as published by the Free Software Foundation; either
 * version 2.1 of the License, or (at your option) any later version.
 *
 */

#ifndef MB_UTIL_HPP
#define MB_UTIL_HPP

#include "moab/MOABConfig.h"
#include "moab/Forward.hpp"
#include "moab/CartVect.hpp"

#include <cmath>
#include <limits>
//#define moab_isfinite( f ) std::isfinite( f )
template<typename T>
inline bool moab_isfinite(T x) {
#if defined(_MSC_VER) && (_MSC_VER < 1800)
    // Old MSVC does not support std::isfinite
    return _finite(static_cast<double>(x)) != 0;
#else
    // Always use the standard C++11 version
    return std::isfinite(x);
#endif
}

namespace moab
{

/** \class Util
 *
 * \brief Utility functions for computational geometry, mathematical calculations, and tag
 *        handling
 */
class Util
{
  public:
    template < typename T >
    static bool is_finite( T value );

    static void normal( Interface* MB, EntityHandle handle, double& x, double& y, double& z );

    static void centroid( Interface* MB, EntityHandle handle, CartVect& coord );

    /** \brief Create a new tag with the same data type, storage type, length, and default
     *         value as \p source_tag, but a different name.
     *
     * The new tag is created empty: no entity has a value explicitly set on it, so (for a
     * dense tag) queries return \p source_tag's default value everywhere until a value is
     * explicitly set. Fails if a tag named \p new_tag_name already exists with a layout that
     * does not match \p source_tag (same semantics as Interface::tag_get_handle).
     */
    static ErrorCode tag_duplicate( Interface* MB, Tag source_tag, const char* new_tag_name, Tag& new_tag );

    /** \brief Copy the value of \p source_tag to \p target_tag on every entity in \p entities.
     *
     * Both tags must be fixed-length (not MB_TAG_VARLEN) and have the same number of bytes
     * per entity; returns MB_VARIABLE_DATA_LENGTH or MB_TYPE_OUT_OF_RANGE otherwise.
     */
    static ErrorCode tag_copy( Interface* MB, Tag source_tag, Tag target_tag, const Range& entities );

    // static void edge_centers(Interface *MB, EntityHandle handle, std::vector<CartVect>
    // &coords_list);

    // static void face_centers(Interface *MB, EntityHandle handle, std::vector<CartVect>
    // &coords_list);

  private:
    Util() {}
};

template < typename T >
inline bool Util::is_finite( T value )
{
    return moab_isfinite( (double)value );
}

}  // namespace moab

#endif
