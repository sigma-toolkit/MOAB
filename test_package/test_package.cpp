// Minimal consumer of the MOAB Conan package: create a hexahedron and query it back.
#include "moab/Core.hpp"

#include <iostream>

int main()
{
    moab::Core mb;
    const double coords[] = { 0, 0, 0, 1, 0, 0, 1, 1, 0, 0, 1, 0, 0, 0, 1, 1, 0, 1, 1, 1, 1, 0, 1, 1 };
    moab::Range verts;
    if( mb.create_vertices( coords, 8, verts ) != moab::MB_SUCCESS ) return 1;
    moab::EntityHandle conn[8];
    std::copy( verts.begin(), verts.end(), conn );
    moab::EntityHandle hex;
    if( mb.create_element( moab::MBHEX, conn, 8, hex ) != moab::MB_SUCCESS ) return 1;

    int nverts = 0, nhex = 0;
    mb.get_number_entities_by_type( 0, moab::MBVERTEX, nverts );
    mb.get_number_entities_by_type( 0, moab::MBHEX, nhex );
    std::cout << "MOAB test_package: " << nverts << " vertices, " << nhex << " hexahedron" << std::endl;
    return ( nverts == 8 && nhex == 1 ) ? 0 : 1;
}
