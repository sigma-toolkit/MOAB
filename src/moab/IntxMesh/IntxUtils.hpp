/*
 * IntxUtils.hpp
 *
 *  Created on: Oct 3, 2012
 */

#ifndef INTXUTILS_HPP_
#define INTXUTILS_HPP_

#include "moab/CartVect.hpp"
#include "moab/Core.hpp"

// Maximum number of edges on each convex polygon of interest.
//
// Several intersection routines use fixed-size stack buffers dimensioned from
// these values, so a mesh containing a cell with more vertices than MAXEDGES
// would overflow them.  Intx2Mesh::FindMaxEdges() checks the actual maximum of
// both input meshes against MAXEDGES and fails with a descriptive error rather
// than corrupting the stack.
//
// Defined here (rather than in Intx2Mesh.hpp) so that IntxUtils.cpp and the
// Intx2Mesh family share a single definition; they used to carry independent
// copies that could silently diverge.
#ifndef MAXEDGES
#define MAXEDGES 16
#endif
#ifndef MAXEDGES2
#define MAXEDGES2 ( 2 * MAXEDGES )  // used for coordinates in plane
#endif

#define CORRTAGNAME "__correspondent"

// Magnitude below which a negative element area is not worth reporting.
//
// Vertices closer together than the merge tolerance (1e-12) are collapsed before
// intersection, so a well-formed overlap mesh contains no slivers large enough to
// produce a meaningful negative area.  Anything under this threshold is rounding
// noise whose sign carries no information; reporting it drowns out the genuinely
// inverted cells the check exists to catch.
#ifndef NEGATIVE_AREA_TOLERANCE
#define NEGATIVE_AREA_TOLERANCE 1.0e-12
#endif

namespace moab
{

class IntxUtils
{
  public:
    // vec utilities that could be common between quads on a plane or sphere
    static inline double dist2( double* a, double* b )
    {
        double abx = b[0] - a[0], aby = b[1] - a[1];
        return sqrt( abx * abx + aby * aby );
    }

    static inline double area2D( double* a, double* b, double* c )
    {
        // (b-a)x(c-a) / 2
        return ( ( b[0] - a[0] ) * ( c[1] - a[1] ) - ( b[1] - a[1] ) * ( c[0] - a[0] ) ) / 2;
    }

    static int borderPointsOfXinY2( double* X,
                                    int nX,
                                    double* Y,
                                    int nY,
                                    double* P,
                                    int* side,
                                    double epsilon_area,
                                    double epsilon_side = 0.0 );

    static int SortAndRemoveDoubles2( double* P, int& nP, double epsilon );
    // the marks will show what edges of blue intersect the red

    static ErrorCode EdgeIntersections2( double* blue,
                                         int nsBlue,
                                         double* red,
                                         int nsRed,
                                         int* markb,
                                         int* markr,
                                         double* points,
                                         int& nPoints );

    // special one, for intersection between rll (constant latitude)  and cs quads
    static ErrorCode EdgeIntxRllCs( double* blue,
                                    CartVect* bluec,
                                    int* blueEdgeType,
                                    int nsBlue,
                                    double* red,
                                    CartVect* redc,
                                    int nsRed,
                                    int* markb,
                                    int* markr,
                                    int plane,
                                    double Radius,
                                    double* points,
                                    int& nPoints );

    // vec utils related to gnomonic projection on a sphere
    // vec utils
    /*
     *
     * position on a sphere of radius R
     * if plane specified, use it; if not, return the plane, and the point in the plane
     * there are 6 planes, numbered 1 to 6
     * plane 1: x=R, plane 2: y=R, 3: x=-R, 4: y=-R, 5: z=-R, 6: z=R
     *
     * projection on the plane will preserve the orientation, such that a triangle, quad pointing
     * outside the sphere will have a positive orientation in the projection plane
     * this is similar logic to
     * /cesm1_0_4/models/atm/cam/src/dynamics/homme/share/coordinate_systems_mod.F90 method:
     * function cart2face(cart3D) result(face_no)
     */
    static void decide_gnomonic_plane( const CartVect& pos, int& oPlane );

    // point on a sphere is projected on one of six planes, decided earlier

    static ErrorCode gnomonic_projection( const CartVect& pos, double R, int plane, double& c1, double& c2 );

    // point on a sphere is projected on plane decided by gnomonic center P, and u, v computed in a previous method
    // these points are in a list axis[3], P, u and v

    static ErrorCode gnomonic_projection_generalized( const CartVect& pos,
                                                      const CartVect axis[3],
                                                      double& c1,
                                                      double& c2 );

    // given a mesh on a hemisphere, and a point P that defines the hemisphere, project the mesh
    // on a plane tangent at P (gnomonic plane at P)
    static ErrorCode global_gnomonic_projection_general( Interface* mb,
                                                         EntityHandle inSet,
                                                         CartVect P,
                                                         EntityHandle& outSet );
    // given the position on plane (one out of 6), find out the position on sphere
    static ErrorCode reverse_gnomonic_projection( const double& c1,
                                                  const double& c2,
                                                  double R,
                                                  int plane,
                                                  CartVect& pos );

    // given a mesh on the sphere, project all centers in 6 gnomonic planes, or project mesh too
    static void gnomonic_unroll( double& c1, double& c2, double R, int plane );

    // given a mesh on the sphere, project all centers in 6 gnomonic planes, or project mesh too
    static ErrorCode global_gnomonic_projection( Interface* mb,
                                                 EntityHandle inSet,
                                                 double R,
                                                 bool centers_only,
                                                 EntityHandle& outSet );

    // given a point P, |P| > 0, find u,v directions for the gnomonic projection plane perpendicular to OP
    // the result will be a cartesian coordinate system centered at P, and 2 unit vectors at P that
    // define the gnomonic plane orientation around P, such as a positive oriented triangle on a sphere will
    // remain positive oriented after projection in the plane.
    // all vertices in this projection will be on one hemisphere to the side of P
    // the orientation of u and v uniquely determine the gnomonic plane orientation, and u x v should be in OP direction
    // also, u and v are in plane, and perpendicular to each other
    static ErrorCode gnomonic_projection_plane_at_point( CartVect P, CartVect& u, CartVect& v );

    static void transform_coordinates( double* avg_position, int projection_type );
    /*
    *   other methods to convert from spherical coord to cartesian, and back
    *   A spherical coordinate triple is (R, lon, lat)
    *   should we store it as a CartVect? probably not ...
    *   /cesm1_0_4/models/atm/cam/src/dynamics/homme/share/coordinate_systems_mod.F90
    *
        enforce three facts:
        ! ==========================================================
        ! enforce three facts:
        !
        ! 1) lon at poles is defined to be zero
        !
        ! 2) Grid points must be separated by about .01 Meter (on earth)
        !    from pole to be considered "not the pole".
        !
        ! 3) range of lon is { 0<= lon < 2*pi }
        !
        ! 4) range of lat is from -pi/2 to pi/2; -pi/2 or pi/2 are the poles, so there the lon is 0
        !
        ! ==========================================================
    */
    struct SphereCoords
    {
        double R, lon, lat;
    };

    static SphereCoords cart_to_spherical( CartVect& );

    static CartVect spherical_to_cart( SphereCoords& );

    /*
     *  create a mesh used mainly for visualization for now, with nodes corresponding to
     *   GL points, a so-called refined mesh, with NP nodes in each direction.
     *   input: a range of quads (coarse), and  a desired order (NP is the number of points), so it
     *   is order + 1
     *
     *   output: a set with refined elements; with proper input, it should be pretty
     *   similar to a Homme mesh read with ReadNC
     */
    // ErrorCode SpectralVisuMesh(Interface * mb, Range & input, int NP, EntityHandle & outputSet,
    // double tolerance);

    /*
     * given an entity set, get all nodes and project them on a sphere with given radius
     */
    /**
     * Project the vertices of a set onto the sphere of radius R about the origin. A vertex whose
     * radius is already within rel_tol*R of R is left untouched (rel_tol = 0 projects every
     * vertex, the historical behaviour).
     */
    static ErrorCode ScaleToRadius( Interface* mb, EntityHandle set, double R, double rel_tol = 0.0 );

    static double distance_on_great_circle( CartVect& p1, CartVect& p2 );

    // break the nonconvex quads into triangles; remove the quad from the set? yes.
    // maybe radius is not needed;
    //
    static ErrorCode enforce_convexity( Interface* mb, EntityHandle set, int rank = 0 );

    // this could be larger than PI, because of orientation; useful for non-convex polygons
    static double oriented_spherical_angle( const double* A, const double* B, const double* C );

    // looking at quad connectivity, collapse to triangle if 2 nodes equal
    // then delete the old quad
    static ErrorCode fix_degenerate_quads( Interface* mb, EntityHandle set );

    // distance along a great circle on a sphere of radius 1
    static double distance_on_sphere( double la1, double te1, double la2, double te2 );

    /* End Analytical functions */

    /*
     * given 2 arcs AB and CD, compute the unique intersection point, if it exists
     *  in between
     */
    static ErrorCode intersect_great_circle_arcs( double* A, double* B, double* C, double* D, double R, double* E );
    /*
     * given 2 arcs AB and CD, compute the intersection points, if it exists
     *  AB is a great circle arc
     *  CD is a constant latitude arc
     */
    static ErrorCode intersect_great_circle_arc_with_clat_arc( double* A,
                                                               double* B,
                                                               double* C,
                                                               double* D,
                                                               double R,
                                                               double* E,
                                                               int& np );

    // ErrorCode  set_edge_type_flag(Interface * mb, EntityHandle sf1);

    static int borderPointsOfCSinRLL( CartVect* redc,
                                      double* red2dc,
                                      int nsRed,
                                      CartVect* bluec,
                                      int nsBlue,
                                      int* blueEdgeType,
                                      double* P,
                                      int* side,
                                      double epsil );

    // used only by homme
    static ErrorCode deep_copy_set_with_quads( Interface* mb, EntityHandle source_set, EntityHandle dest_set );

    // used to 'repair' scrip-like meshes
    static ErrorCode remove_duplicate_vertices( Interface* mb,
                                                EntityHandle file_set,
                                                double merge_tol,
                                                std::vector< Tag >& tagList );

    static ErrorCode remove_padded_vertices( Interface* mb, EntityHandle file_set, std::vector< Tag >& tagList );
    // used now to compute maximum diagonal for a range of cells
    static ErrorCode max_diagonal( Interface* mb, Range cells, int max_edges, double& diagonal );
};

class IntxAreaUtils
{
  public:
    enum AreaMethod
    {
        lHuiller        = 0,
        Girard          = 1,
        GaussQuadrature = 2,
        //! Van Oosterom & Strackee (1983): the signed spherical excess of a triangle
        //! evaluated as 2*atan2( A . (B x C), 1 + A.B + B.C + C.A ).
        //!
        //! Unlike l'Huilier this stays accurate for slivers -- the arguments never
        //! suffer the cancellation that makes tan((s-a)/2) lose all significance when
        //! a triangle degenerates -- and it returns the sign directly, so no separate
        //! orientation test is needed.  Cost is the same O(1) as l'Huilier, with no
        //! quadrature involved.  Measured against a 60-digit reference on collapsing
        //! triangles (relative error, exact area in parentheses):
        //!
        //!     offset 1e-05 (1e-09 sr):  lHuiller 1.8e-14   VOS 2.1e-16
        //!     offset 1e-09 (1e-13 sr):  lHuiller 1.2e-06   VOS 0
        //!     offset 1e-13 (1e-17 sr):  lHuiller 1.0e+00   VOS 0
        //!
        //! l'Huilier returns exactly zero below roughly 1e-15 sr, which is what makes
        //! RLL polar caps and intersection slivers report bogus (often negative) areas.
        VanOosteromStrackee = 3
    };

    //! Default area method used throughout the intersection and remapping code.
    static const AreaMethod DEFAULT_AREA_METHOD = VanOosteromStrackee;

    explicit IntxAreaUtils( AreaMethod p_eAreaMethod = DEFAULT_AREA_METHOD ) : m_eAreaMethod( p_eAreaMethod ) {}

    //! Map a user-facing name ("lhuiller", "girard", "gquad", "vos") to an AreaMethod.
    //! Returns false if the name is not recognized.
    static bool area_method_from_name( const std::string& name, AreaMethod& method );

    //! Inverse of area_method_from_name(), for diagnostics.
    static const char* area_method_name( AreaMethod method );

    ~IntxAreaUtils() {}

    /*
     * utilities to compute area of a polygon on which all edges are arcs of great circles on a
     * sphere
     */
    /*
     * this will compute the spherical angle ABC, when A, B, C are on a sphere of radius R
     *  the radius will not be needed, usually, just for verification the points are indeed on that
     * sphere the center of the sphere is at origin (0,0,0) this angle can be used in Girard's
     * theorem to compute the area of a spherical polygon
     */
    double spherical_angle( const double* A, const double* B, const double* C, double Radius );

    double area_spherical_triangle( const double* A, const double* B, const double* C, double Radius );

    double area_spherical_polygon( const double* A, int N, double Radius, int* sign = NULL );

    double area_spherical_element( Interface* mb, EntityHandle elem, double R );

    double area_on_sphere( Interface* mb, EntityHandle set, double R );

    ErrorCode positive_orientation( Interface* mb, EntityHandle set, double R );

  private:
    /* lHuiller method for computing area on a spherical triangle */
    double area_spherical_triangle_lHuiller( const double* ptA, const double* ptB, const double* ptC, double Radius );

    /* lHuiller method for computing area on a spherical polygon */
    double area_spherical_polygon_lHuiller( const double* A, int N, double Radius, int* sign = NULL );

    /* Girard method for computing area on a spherical triangle with spherical excess */
    double area_spherical_triangle_girard( const double* A, const double* B, const double* C, double Radius );

    /* Girard method for computing area on a spherical polygon with spherical excess */
    double area_spherical_polygon_girard( const double* A, int N, double Radius );

    /* Van Oosterom & Strackee method for the signed area of a spherical triangle */
    double area_spherical_triangle_VOS( const double* A, const double* B, const double* C, double Radius );

    /* Van Oosterom & Strackee method for the signed area of a spherical polygon,
     * accumulated as a triangle fan from the first vertex */
    double area_spherical_polygon_VOS( const double* A, int N, double Radius, int* sign = NULL );

#ifdef MOAB_HAVE_TEMPESTREMAP
    /* Gauss-quadrature based integration method for computing area on a spherical triangle */
    double area_spherical_triangle_GQ( const double* ptA, const double* ptB, const double* ptC );

    /* Gauss-quadrature based integration method for computing area on a spherical polygon element
     */
    double area_spherical_polygon_GQ( const double* A, int N );
#endif

  private:
    /* data */
    AreaMethod m_eAreaMethod;
};

}  // namespace moab
#endif /* INTXUTILS_HPP_ */
