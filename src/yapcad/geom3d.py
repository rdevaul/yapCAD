## geom3d, enhanced two- and three-dimensional geometry support for yapCAD
## started on Thu Oct  1 13:52:45 PDT 2020
## Richard W. DeVaul

from yapcad.geom import *
from yapcad.geom_util import *
from yapcad.xform import *
from functools import reduce
from itertools import chain
import os
from yapcad.octtree import NTree

from yapcad.triangulator import triangulate_polygon
import yapcad.boolean.native as _boolean_native
_DEFAULT_RAY_TOL = _boolean_native._DEFAULT_RAY_TOL
invalidate_surface_octree = _boolean_native.invalidate_surface_octree
surface_octree = _boolean_native.surface_octree
_surface_from_triangles = _boolean_native._surface_from_triangles
_iter_triangles_from_surface = _boolean_native._iter_triangles_from_surface
_iter_triangles_from_solid = _boolean_native._iter_triangles_from_solid
stitch_open_edges = _boolean_native.stitch_open_edges
stitch_solid = _boolean_native.stitch_solid
solid_contains_point = _boolean_native.solid_contains_point
solids_intersect = _boolean_native.solids_intersect


"""
==========================================================
geom3d -- functional 3D geometry representation for yapCAD
==========================================================

The geometric representations of point, line, arc, poly, and
geomlist provided by ``yapcad.geom`` are suitable for representing
zero- or one-dimensional figures embedded in a three-dimensional
space.  And while there is no requirement that the representations
provided by ``yapcad.geom`` (such as an arc, line, or polyline) lie in
the XY plane, many of the functions in yapcad.geom are explicitly
intended to perform computational geometry operations on XY-planar
entities. 

Further, while a closed figure described by ``yapcad.geom`` may
implicitly bound a two-dimensional face, there is no direct support
for working with two-dimensional surfaces provided by that module.
There is no direct support of any kind for working with
three-dimemnsional volumes in ``yapcad.geom``.

In this module we specify representations for two-dimensional surfaces
and bounded three-dimensional volumes, and provide tools for working
with them in implicit, parametric form as well as in explicit,
triangulated form.

The goal of the ``geom3d.yapcad module`` is to allow for the
construction of two-dimensinal surfaces and three-dimensional
geometry for the purposes of modeling, computational geometry, and
rendering.  Specifically, we wish to support the following:

(1) Support the implicit representation of three-dimensional
geometry, and the performance of constructive solid geometry
operations on this implicit geometry (union, intersection,
difference) to produce more complex implicit three dimensional
forms. 

(2) Support the implicit representation of two dimensional
surfaces, such as a planar surface specified by three points, or
the surface of a three-dimensional object like a sphere, and allow
for computational geometry operations on these surfaces, such as
intersection operations, to produce explicit one-dimensional
objects, such as lines, arcs, etc.

(3) support the conversion of an implicit two-dimensional surface
to an explicit, teselated triangluar geometry that may be easily
rendered using a conventional 3D graphics rendering pipline, such
as OpenGL

(4) Support for the conversion of implicit three-dimenaional
constructive solid geometry into an explicit, contiguous closed
surface representation using the marching cubes algortihm, or any
other user-specified conversion algoritm, for the purposes of
interactive 3D rendering and conversion to 3D CAM formats, such as
STL.

Structures for 2D/3D geometry
=============================

surfaces
--------

``surface = ['surface',vertices,normals,faces,boundary,holes]``, where:

           ``vertices`` is a list of ``yapcad.geom`` points,

           ``normals`` is a list of ``yapcad.geom`` direction vectors
           of the same length as ``vertices``,

           ``faces`` is the list of faces, which is to say lists
           of three indices that refer to the vertices of the triangle
           that represents each face,

           ``boundary`` is a list of indices for the vertices that form
           the outer perimeter of the surface, or [] if the surface
           has no boundary, such as that of a torus or sphere

           ``holes`` is a (potentially zero-length) list of lists of
           holes, each of which is a non-zero list of three or more
           indices of vertices that form the perimeter of any holes in
           the surface.

A surface has an inside and an outside.  To deterine which side of a
surface a point lies on, find the closest face and determine if the
point lies on the positive or negative side of the face.

Solids
------

To represent a completely bounded space (a space for which any point
can be unambiguously determined to be inside or outside) there is the
``solid`` representation.  A solid is composed of zero or more
surfaces, and may be completely empty, as empty solids are legal
products of constructive solid geometry operations like intersection
and difference.

The gurantee, which is not enforced by the representation, is that for
any point inside the bounding box of the solid, and for any point
chosen outside the bounding box of the solid, a line drawn between the
two will have either even (or zero), or odd point intersections (as
opposed to tangent intersections), regardless of the choice of the
outside-the-bounding-box point.

Solids have optional associated metadata about the material properties
of the solid and about how it was constructed.  

For example, material properties might include OpenGL-type rendering
data, mechanical properties, or a reference to a material dictionary
that includes both.

Construction meta-data might include the model-file and material-file
name from which the geometry was loaded, the polygon from which the
solid was extruded (and associated extrusion parameters), or the
function call with parameters for algorithmically-generated geometry. 

``solid = ['solid', surfaces, material, construction ]``, where:

           ``surfaces`` is a list of surfaces with contiguous boundaries
           that completely encloses an interior space,

           ``material`` is a list of domain-specific representation of
           the material properties of the solid, which may be empty.
           This information may be used for rendering or simulating
           the properties of the solid.

           ``construction`` is a list that contains information about
           how the solid was constructed, and may be empty

Topology Analysis
-----------------

Two key functions are provided for analyzing solid topology:

``issolidclosed(solid)`` -- Verifies that a solid is topologically closed
by ensuring every edge is shared by exactly two faces across all surfaces.
This is essential for determining if a solid properly encloses a volume
without gaps or holes. Returns True if closed, False otherwise.

``volumeof(solid)`` -- Calculates the volume enclosed by a closed solid
using the divergence theorem. Requires that the solid be topologically
closed (verified by calling ``issolidclosed()``). Returns the volume
as a non-negative floating point number.

Example usage::

    from yapcad.geom3d_util import prism
    from yapcad.geom3d import issolidclosed, volumeof

    cube = prism(2, 2, 2)
    if issolidclosed(cube):
        vol = volumeof(cube)  # Returns 8.0


Assembly
--------

Assemblies are lists of elements, which are solids or assemblies, in
which each list has an associated geometric transformation.

``assembly = ['assembly', transform, elementlist]``, where:

            ``transform = [xformF, xformR]``, a pair of forward and inverse
              transformation matricies such that ``xformF`` * ``xformR`` = 
              the identity matrix.  

            ``elementlist = [element0, elememnt1, ... ]``, in which each
              list element is either a valid ``solid`` or ``assembly``.

"""

def signedPlaneDistance(p,p0,n):
    """Given a point on the plane ``p0``, and the unit-length plane
    normal ``n``, determine the signed distance to the plane.
    """
    return dot(sub(p,p0),n)

def tri2p0n(face,basis=False):
    """Given ``face``, a non-degenrate poly of length 3, return the center
    point and normal of the face, otherwise known as the Hessian
    Normal Form: https://mathworld.wolfram.com/HessianNormalForm.html

    In addition, if ``basis==True``, calculate an orthnormal basis
    vectors implied by the triangle, with the x' vector aligned with
    the p1-p2 edge, the z' vector as the nornal vector, and the y'
    vector as -1 * x' x z', and return the transformation matrix that
    will transform a point in world coordinates to a point in the
    orthonormal coordinate system with the origin at the center
    point. Return that transformation matrix and its inverse.

    """
    # import pdb ; pdb.set_trace()
    p1=face[0]
    p2=face[1]
    p3=face[2]
    p0 = scale3(add(p1,add(p2,p3)),1.0/3.0)
    v1=sub(p2,p1)
    v2=sub(p3,p2)
    c= cross(v1,v2)
    m = mag(c)
    if m < epsilon:
        raise ValueError('degenerate face in tri2p0n')
    n= scale3(c,1.0/m)
    n[3] = 0.0 #direction vectors lie in the w=0 hyperplane
    if not basis:
        return [p0,n]
    else:
        # compute orthonormal basis vectors
        x=scale3(v1,1.0/mag(v1))
        z=n
        y=scale3(cross(x,z),-1)
        # direction vectors lie in the w=0 hyperplane
        x[3] = y[3] = z[3] = 0.0
        # build the rotation matrix
        T = [x,
             y,
             z,
             [0,0,0,1]]
        rm = Matrix(T)
        # build translation matrix
        tm = Translation(scale3(p0,-1))
        # make composed matrix
        forward = rm.mul(tm)
        # make inverse matrix
        rm.trans=True
        inverse =  Translation(p0).mul(rm)
        return [p0,n,forward,inverse]
    

def signedFaceDistance(p,face):
    """given a test point ``p`` and a three-point face ``face``, determine
    the minimum signed distance of the test point from the face.  Any
    point lying in the positive normal direction or on the surface of
    the plane will result in a zero or positive distace.  Any point
    lying in the negative normal direction from the surface of the
    plane will result in a negative distance.

    """
    p0,n = tuple(tri2p0n(face))
    d = sub(p,face[0])
    m = -dot(d,n) # negative of distance of p from plane
    a = add(p,scale3(n,m)) # projection of point p into plane

    # create a coordinate system based on the first face edge and the
    # plane normal
    v1 = sub(face[1],face[0])
    v2 = sub(face[2],face[0])
    vx = scale3(v1,1.0/mag(v1))
    vy = scale3(cross(vx,n),-1)
    vz = n
    p1=[0,0,0,1]
    p2=[mag(v1),0,0,1]
    p3=[dot(v2,vx),dot(v2,vy),0,1]
    aa= sub(a,face[0])
    aa=[dot(aa,vx),dot(aa,vy),0,1]

    #barycentric coordinates for derermining if projected point falls
    #inside face
    lam1,lam2,lam3 = tuple(barycentricXY(aa,p1,p2,p3))
    inside = ( (lam1 >= 0.0 and lam1 <= 1.0) and
               (lam2 >= 0.0 and lam2 <= 1.0) and
               (lam3 >= 0.0 and lam3 <= 1.0) )

    ind = 0 # in-plane distance is zero if projected point inside
            # triangle
    if not inside:
        d1 = linePointXY([p1,p2],aa,distance=True)
        d2 = linePointXY([p2,p3],aa,distance=True)
        d3 = linePointXY([p3,p1],aa,distance=True)
        ind = min(d1,d2,d3) #in-plane distance is smallest distance from each edge
            
    if close(m,0): # point lies in plane
        return ind
    else:
        dist = sqrt(m*m+ind*ind) # total distance is hypotenuse of
                                 # right-triangle of in-plane and
                                 # out-plane distance
        return copysign(dist,-1*m)

def linePlaneIntersect(lne,plane="xy",inside=True):
    """Function to calculate the intersection of a line and a plane.

    ``line`` is specified in the usual way as two points.  ``plane``
    is either specified symbolicly as one of ``["xy","yz","xz"]``, a
    list of three points, or a planar coordinate system in the form of
    ``[p0,n,forward,reverse]``, where ``p0`` specifies the origin in
    world coordinates, ``n`` is the normal (equivalent to the ``z``
    vector), and ``forward`` and ``reverse`` are transformation
    matricies that map from world into local and local into world
    coordinates respectively.

    Returns ``False`` if the line and plane do not intersect, or if
    ``inside==True`` and the point of intersection is outside the line
    interval.  Returns the point of intersection otherwise.

    NOTE: if plane is specified as three points, then setting
    ``inside=True`` will also force a check to see if the intersection
    point falls within the specified triangle.

    """

    def lineCardinalPlaneIntersect(lne,idx,inside=True):
        if close(lne[0][idx]-lne[1][idx],0.0): #degenerate
            return False
        # (1-u)*l[0][idx] + u*l[1][idx] = 0.0
        # u*(l[1][idx]-l[0][idx]) = l[0][idx]
        # u = l[0][idx]/(l[1][idx]-l[0][idx])
        u = lne[0][idx]/(lne[0][idx]-lne[1][idx])
        if inside and (u < 0.0 or u > 1.0):
            return False
        else:
            return sampleline(lne,u)

    # is the plane specified symbolicaly?
    trangle = False
    idx = -1
    if plane=="xy":
        idx=2
    elif plane=="yz":
        idx=0
    elif plane=="xz":
        idx=1

    if idx > -1:
        return lineCardinalPlaneIntersect(lne,idx,inside)
    else:
        if istriangle(plane):
            triangle = True
            tri = plane
            plane = tri2p0n(plane,basis=True)
            tri2 = [ plane[2].mul(tri[0]),
                     plane[2].mul(tri[1]),
                     plane[2].mul(tri[2]) ]
        else:
            raise ValueError('non-plane passed to linePlaneIntersect')
        # otherwise assume that plane is a valid planar basis

        # transform into basis with plane at z=0
        l2 = [plane[2].mul(lne[0]),plane[2].mul(lne[1])]
        p = lineCardinalPlaneIntersect(l2,2,inside)
        if not p:
            return False
        else:
            if triangle and not isInsideTriangleXY(p,tri2):
                return False
            return plane[3].mul(p)
        

def triTriIntersect(t1,t2,inside=True,inPlane=False,basis=None):

    """Function to compute the intersection of two triangles.  Returns
    ``False`` if no intersection, a line (a list of two points) if the
    planes do not overlap and there is a linear intersection, and a
    polygon (list of three or more points) if the triangles are
    co-planar and overlap.
    
    If ``inside == True`` (default) return line-segment or poly
    intersection that falls inside both bounded triangles, otherwise
    return a line segment that lies on the infinite linear
    intersection of two planes, or False if planes are degenerate.

    If ``inPlane==True``, return the intersection as a poly in the
    planar coordinate system implied by ``t1``, or in the planar
    coordinate system specified by ``basis``

    If ``basis`` is not ``False``, it should be planar coordinate
    system in the form of ``[p0,n,forward,reverse]``, where ``p0``
    specifies the origin in world coordinates, ``n`` is the normal
    (equivalent to the ``z`` vector), and ``forward`` and ``reverse``
    are transformation matricies that map from world into local and
    local into world coordinates respectively.

    NOTE: when ``basis`` is True and ``inPlane`` is False, it is
    assumed that ``basis`` is a planar basis computed by tri2p0n
    coplanar with ``t1``.

    """
    if not basis:
        #create basis from t1
        basis = tri2p0n(t1,basis=True)
    p01,n1,tfor,tinv = tuple(basis)

    p02,n2 = tuple(tri2p0n(t2,basis=False))

    #transform both triangles into new coordinate system
    t1p = list(map(lambda x: tfor.mul(x),t1))
    t2p = list(map(lambda x: tfor.mul(x),t2))

    # check for coplanar case
    if (abs(t2p[0][2]) <= epsilon and abs(t2p[1][2]) <= epsilon
        and abs(t2p[2][2]) <= epsilon):
        if not inside:
            if inPlane:
                return t2p
            else:
                return t2
        else: # return poly that is in-plane intersection
            intr = combineglist(t1p,t2p,'intersection')
            if len(intr) < 1: #no intersection
                return False
            else:
                if inPlane:
                    return intr
                else:
                    return transform(intr,tinv)
    # not coplanar, check to see if planes are parallel
    if vclose(n1,n2):
        return False #yep, degenerate

    if inside:
        # check to see if t2p lies entirely above or below the z=0 plane
        if ((t2p[0][2] > epsilon and t2p[1][2] > epsilon and t2p[2][2] > epsilon)
            or
            (t2p[0][2] < -epsilon and t2p[1][2] < -epsilon and
             t2p[2][2] < -epsilon)):
            return False
        # linear intersection.  Figure out which two of three lines
        # cross the z=0 plane

    # this should work whether or not the intersection is
    # inside t2.
    ip1 = linePlaneIntersect([t2p[0],t2p[1]],"xy",False)
    ip2 = linePlaneIntersect([t2p[1],t2p[2]],"xy",False)
    ip3 = linePlaneIntersect([t2p[2],t2p[0]],"xy",False)

    a=ip1
    b=ip2
    if not a:
        a=ip3
    if not b:
        b=ip3
    if inPlane:
        return [a,b]
    else:
        return [tinv.mul(a),tinv.mul(b)]
    
def surface(*args):
    """given a surface or a list of surface parameters as arguments,
    return a conforming surface representation.  Checks arguments
    for data-type correctness.

    """
    if args==[]:
        # empty surface
        return ['surface',[],[],[],[],[] ]
    if len(args) == 1:
        # one argument, produce a deep copy of surface (it that is
        # what it is)
        if issurface(args[0],fast=False):
            return deepcopy(args[0])
    if len(args) >= 3 and len(args) <= 6:
        vrts = args[0]
        nrms = args[1]
        facs = args[2]
        bndr = []
        hle = []
        metadata = None

        if not (isinstance(vrts,list) and isinstance(nrms,list)
                and isinstance(facs,list) and len(vrts) == len(nrms)):
            raise ValueError('bad arguments to surface')

        extras = list(args[3:])
        for item in extras:
            if isinstance(item, dict):
                if metadata is not None:
                    raise ValueError('multiple metadata dictionaries passed to surface')
                metadata = item
            elif isinstance(item, list):
                if not bndr:
                    bndr = item
                elif not hle:
                    hle = item
                else:
                    raise ValueError('too many list arguments passed to surface')
            else:
                raise ValueError('bad arguments to surface')

        surf = ['surface',vrts,nrms,facs,bndr,hle]
        if metadata is not None:
            if not isinstance(metadata, dict):
                raise ValueError('surface metadata must be a dict')
            surf.append(metadata)
        if issurface(surf,fast=False):
            return surf
    raise ValueError('bad arguments to surface')

def surfacebbox(s):
    """return bounding box for surface"""
    if not issurface(s):
        raise ValueError('bad surface passed to surfacebbox')
    return polybbox(s[1])
    



def solid_boolean(a, b, operation, tol=_DEFAULT_RAY_TOL, *, stitch=False, engine=None):
    """Perform a boolean operation (union, intersection, difference) on two solids.

    Engine selection:
    - If ``engine`` parameter or ``YAPCAD_BOOLEAN_ENGINE`` env var is set,
      that engine is used explicitly (backward compatible behavior).
      ``'sdf'`` selects the field engine, which requires both operands to
      be SDF-authored.
    - Otherwise, when both solids were authored as signed distance fields,
      their fields are combined (see :mod:`yapcad.sdf.booleans`): exact,
      unable to fail, and the result stays SDF-authoritative.
    - Otherwise, auto-selects OCC BREP engine when available and both solids
      have BREP metadata, falling back to mesh engine on failure or when
      BREP data is missing.
    - Fallback mesh engine is selectable via ``YAPCAD_MESH_BOOLEAN_ENGINE``.
      Unset, it is manifold3d when installed (robust, and float64 via
      ``Mesh64``), else 'native'.  If manifold3d refuses an operand as not a
      closed 2-manifold, the native engine is tried, with a warning.

    Environment variables:
    - ``YAPCAD_BOOLEAN_ENGINE``: Force specific engine ('native', 'trimesh',
      'occ', 'manifold', 'sdf')
    - ``YAPCAD_MESH_BOOLEAN_ENGINE``: Fallback mesh engine ('native',
      'trimesh' or 'manifold')
    - ``YAPCAD_TRIMESH_BACKEND``: Backend for trimesh engine (e.g., 'manifold', 'blender')
    """
    # Lazy import to avoid circular dependency (geom3d -> brep -> metadata -> geom3d)
    from yapcad.brep import occ_available, has_brep_data

    # Explicit engine override takes precedence (backward compatible)
    explicit_engine = engine or os.environ.get('YAPCAD_BOOLEAN_ENGINE')
    if explicit_engine:
        return _dispatch_boolean_engine(explicit_engine, a, b, operation, tol, stitch)

    # Two SDF-authored operands combine as fields.  This runs before the OCC
    # path even when both carry derived BREPs: the result keeps its tree, and
    # gets a BREP replayed from the combined tree when that is possible.
    if _is_sdf_solid(a) and _is_sdf_solid(b):
        from yapcad.sdf.booleans import combine_solids
        return combine_solids(a, b, operation)

    # Auto-select: prefer OCC BREP when available and both solids have BREP data
    if occ_available() and has_brep_data(a) and has_brep_data(b):
        try:
            from yapcad.boolean import occ_engine
            return occ_engine.solid_boolean(a, b, operation)
        except Exception:
            pass  # Fall through to mesh engine

    # Fallback to a mesh engine. yapcad.boolean.selection owns the policy, so
    # that the DSL's batched fast path resolves it the same way.
    from yapcad.boolean.selection import preferred_mesh_engine
    mesh_engine, named = preferred_mesh_engine()

    # A named engine fails loudly; only the default falls back.
    if named:
        return _dispatch_boolean_engine(mesh_engine, a, b, operation, tol, stitch)

    if mesh_engine == 'manifold':
        from yapcad.boolean import manifold_engine
        try:
            return manifold_engine.solid_boolean(a, b, operation)
        except manifold_engine.NotManifoldError as exc:
            import warnings
            warnings.warn(f"{exc}; falling back to the native mesh engine",
                          RuntimeWarning, stacklevel=2)
        return _dispatch_boolean_engine('native', a, b, operation, tol, stitch)

    return _dispatch_boolean_engine(mesh_engine, a, b, operation, tol, stitch)


def _dispatch_boolean_engine(engine_spec, a, b, operation, tol, stitch):
    """Dispatch to a specific boolean engine by name."""
    backend = None
    if engine_spec and ':' in engine_spec:
        selected, backend = engine_spec.split(':', 1)
    else:
        selected = engine_spec

    if selected == 'native':
        return _boolean_native.solid_boolean(a, b, operation, tol=tol, stitch=stitch)
    if selected == 'trimesh':
        from yapcad.boolean import trimesh_engine
        backend = backend or os.environ.get('YAPCAD_TRIMESH_BACKEND')
        return trimesh_engine.solid_boolean(a, b, operation, tol=tol, stitch=stitch, backend=backend)
    if selected == 'occ':
        from yapcad.boolean import occ_engine
        return occ_engine.solid_boolean(a, b, operation)
    if selected == 'manifold':
        from yapcad.boolean import manifold_engine
        return manifold_engine.solid_boolean(a, b, operation)
    if selected == 'sdf':
        from yapcad.sdf.booleans import combine_solids
        return combine_solids(a, b, operation)
    raise ValueError(f'unknown boolean engine {engine_spec!r}')


def _is_sdf_solid(x):
    """True if ``x`` carries an SDF construction tree.

    Checked on the raw slot so that a boolean between ordinary solids never
    imports the SDF subsystem.
    """
    record = x[3] if isinstance(x, list) and len(x) > 3 else None
    return isinstance(record, list) and bool(record) and record[0] == 'sdf'

def issurface(s,fast=True):
    """
    Check to see if ``s`` is a valid surface.
    """
    def filterInds(inds,verts):
        l = len(verts)
        if l < 3:
            return False
        return (len(list(filter(lambda x: not (isinstance(x,int) or
                                               x < 0 or x >= l),
                                inds))) == 0)

    if not isinstance(s,list) or len(s) not in (6,7) or s[0] != 'surface':
        return False
    if fast:
        return True
    else:
        verts=s[1]
        norms=s[2]
        faces=s[3]
        boundary= s[4]
        holes= s[5]
        metadata = s[6] if len(s) == 7 else None
        if (not ispoly(verts) or
            not isdirectlist(norms) or
            len(verts) != len(norms)):
            return False
        l = len(verts)
        if (len(list(filter(lambda x: not len(x) == 3, faces))) > 0):
            return False
        # Use chain.from_iterable instead of reduce for O(n) performance
        if not filterInds(chain.from_iterable(faces), verts):
            return False
        if not filterInds(boundary,verts):
            return False
        if len(holes)>0:
            for h in holes:
                if not filterInds(h,verts):
                    return False
        if metadata is not None and not isinstance(metadata, dict):
            return False
        return True

## save pointers to the yapcad.geom transformation functions
geom_rotate = rotate
geom_translate = translate
geom_scale = scale
geom_mirror = mirror

def rotatesurface(s,ang,cent=point(0,0,0),axis=point(0,0,1.0),mat=False):
    """ return a rotated copy of the surface"""
    if close(ang,0.0):
        return deepcopy(s)
    if not mat: # if matrix isn't pre-specified, calculate it
        if vclose(cent,point(0,0,0)):
            mat = xform.Rotation(axis,ang)
        else:
            mat = xform.Translation(cent)
            mat = mat.mul(xform.Rotation(axis,ang))
            mat = mat.mul(xform.Translation(cent,inverse=True))
    s2 = deepcopy(s)
    #import pdb ; pdb.set_trace()
    s2[1] = geom_rotate(s2[1],ang,cent,axis,mat)
    s2[2] = geom_rotate(s2[2],ang,cent,axis,mat)
    return s2

def translatesurface(s,delta):
    """ return a translated copy of the surface"""
    if vclose(delta,point(0,0,0)):
        return deepcopy(s)
    s2 = deepcopy(s)
    for i in range(len(s2[1])):
        s2[1][i] = add(s2[1][i],delta)
    return s2

def mirrorsurface(s,plane):
    """return a mirrored version of a surface.  Currently, the following
    values of "plane" are allowed: 'xz', 'yz', xy'.  Generalized
    arbitrary reflection plane specification will be added in the
    future.

    Note that this is a full surface geometry reflection, and not
    simply a normal reverser.
    """
    s2 = deepcopy(s)
    s2[1] = mirror(s[1],plane)
    s2[2] = mirror(s[2],plane)
    s2[3] = list(map(lambda x: [x[0],x[2],x[1]],s2[3]))
    return s2
    
def reversesurface(s):
    """ return a nomal-reversed copy of the surface """
    s2 = deepcopy(s)
    s2[2] = list(map(lambda x: scale4(x,-1.0),s2[2]))
    s2[3] = list(map(lambda x: [x[0],x[2],x[1]],s2[3]))
    return s2

def scalesurface(s, sx=1.0, sy=False, sz=False, cent=point(0,0,0)):
    """Return a scaled copy of the surface.

    Parameters
    ----------
    s : surface
        The surface to scale.
    sx : float
        Scale factor for x-axis, or uniform scale if sy and sz are False.
    sy : float or False
        Scale factor for y-axis, or False for uniform scaling.
    sz : float or False
        Scale factor for z-axis, or False for uniform scaling.
    cent : point
        Center point for scaling. Default is origin.

    Returns
    -------
    surface
        A scaled copy of the input surface.
    """
    if sy is False and sz is False:
        sy = sz = sx
    if vclose(point(sx, sy, sz), point(1.0, 1.0, 1.0)):
        return deepcopy(s)

    # Build transformation matrix
    if vclose(cent, point(0,0,0)):
        mat = xform.Scale(sx, sy, sz)
    else:
        # T(c) S T(-c): move the centre to the origin, scale, move it back.
        # The reverse order scales about -c, disagreeing with the BREP hooks.
        mat = xform.Translation(cent)
        mat = mat.mul(xform.Scale(sx, sy, sz))
        mat = mat.mul(xform.Translation(cent, inverse=True))

    s2 = deepcopy(s)
    # Transform vertices
    for i in range(len(s2[1])):
        s2[1][i] = mat.mul(s2[1][i])
    # Normals need special handling for non-uniform scaling
    # For non-uniform scale, normals transform by inverse-transpose
    # For uniform scale, normals stay the same (just need normalization)
    if not close(sx, sy) or not close(sy, sz):
        # Non-uniform scaling - normals need inverse transpose
        # Normal transform matrix is inverse-transpose of vertex transform
        inv_scale = xform.Scale(1.0/sx, 1.0/sy, 1.0/sz)
        for i in range(len(s2[2])):
            n = s2[2][i]
            # Apply inverse scale (transpose of inverse = inverse for diagonal)
            n_scaled = inv_scale.mul(point(n[0], n[1], n[2]))
            # Normalize
            length = (n_scaled[0]**2 + n_scaled[1]**2 + n_scaled[2]**2)**0.5
            if length > 1e-10:
                s2[2][i] = vect(n_scaled[0]/length, n_scaled[1]/length, n_scaled[2]/length, 0)
    return s2

def solid(*args):
    """given a solid or a list of solid parameters as arguments,
    return a conforming solid representation.  Checks arguments
    for data-type correctness.

    """
    if not args or (len(args) == 1 and args[0] == []):
        # empty solid, which is legal because we must support
        # empty results of CSG operations, etc.  NOTE: ``args`` is a tuple,
        # so the no-argument case has to be tested as emptiness -- comparing
        # it to a list is always False, which made the documented
        # ``solid()`` spelling fall through to the error at the bottom.
        return ['solid',[],[],[] ]

    # check for "copy constructor" case
    if len(args) == 1 and issolid(args[0],fast=False):
        # one argument, it's a solid.  produce a deep copy of solid
        return deepcopy(args[0])
    
    # OK, step through arguments
    if len(args) >= 1 and len(args) <= 4:
        if not isinstance(args[0],list):
            raise ValueError('bad arguments to solid')
        for srf in args[0]:
            if not issurface(srf):
                raise ValueError('bad arguments to solid')

        surfaces = args[0]
        material = []
        construction = []
        metadata = None
        listargs = 0

        for item in args[1:]:
            if isinstance(item, dict):
                if metadata is not None:
                    raise ValueError('multiple metadata dictionaries passed to solid')
                metadata = item
            elif isinstance(item, list):
                # List arguments are positional: the first is material, the
                # second is construction.  Count the slots rather than testing
                # them for emptiness -- an explicitly empty material list must
                # still consume its slot, or the near-universal
                # ``solid(surfaces, [], construction)`` idiom files the
                # construction record under material.
                if listargs == 0:
                    material = item
                elif listargs == 1:
                    construction = item
                else:
                    raise ValueError('too many list arguments passed to solid')
                listargs += 1
            else:
                raise ValueError('bad arguments to solid')

        sld = ['solid', surfaces, material, construction]
        if metadata is not None:
            sld.append(metadata)
        return sld

    raise ValueError('bad arguments to solid')
            
    
    
def issolid(s,fast=True):

    """
    Check to see if ``s`` is a solid.  NOTE: this function only determines
    if th data structure is correct, it does not verify that the collection
    of surfaces completely bounds a volume of space without holes
    """

    if not isinstance(s,list) or len(s) not in (4,5) or s[0] != 'solid':
        return False
    if fast:
        return True
    else:
                         
        for surface in s[1]:
            if not issurface(surface,fast=fast):
                return False
        if not (isinstance(s[2],list) and isinstance(s[3],list)):
            return False
        if len(s) == 5 and not isinstance(s[4], dict):
            return False
        return True

def solidbbox(sld):
    if not issolid(sld):
        raise ValueError('bad argument to solidbbox')

    box = []
    for surf in sld[1]:
        sb = surfacebbox(surf)
        if not box:
            box = sb
        else:
            box = [point(min(box[0][0], sb[0][0]),
                         min(box[0][1], sb[0][1]),
                         min(box[0][2], sb[0][2])),
                   point(max(box[1][0], sb[1][0]),
                         max(box[1][1], sb[1][1]),
                         max(box[1][2], sb[1][2]))]

    # SDF fallback: a field-authored solid knows where it is whether or not
    # its mesh has been built, and for a deferred solid this is the only
    # answer there is.  Cheap -- the bounds are already on the tree.
    if not box:
        box = _sdf_bbox(sld)

    # BREP fallback when surfaces list is empty (e.g., sweep-generated solids)
    if not box:
        try:
            from yapcad.brep import brep_from_solid
            from OCC.Core.Bnd import Bnd_Box
            from OCC.Core.BRepBndLib import brepbndlib

            brep = brep_from_solid(sld)
            if brep is not None and brep.shape is not None:
                bbox = Bnd_Box()
                brepbndlib.Add(brep.shape, bbox)
                xmin, ymin, zmin, xmax, ymax, zmax = bbox.Get()
                box = [
                    point(xmin, ymin, zmin),
                    point(xmax, ymax, zmax)
                ]
        except Exception:
            pass  # Return empty list if BREP extraction fails

    return box

def _require_mesh(sld, operation):
    """Refuse an operation that needs triangles on a deferred solid.

    An empty surface list is a legal answer in yapCAD -- it is what an empty
    CSG result looks like -- so these functions answer it rather than
    refusing.  A solid whose mesh has not been built yet looks identical and
    deserves the opposite treatment, since "closed", "zero volume" and "no
    shells" would all be wrong about it.  Imported lazily: most solids are
    not fields, and geom3d is imported by the SDF package itself.
    """
    if not (isinstance(sld, list) and len(sld) > 3
            and isinstance(sld[3], list) and sld[3][:1] == ['sdf']):
        return
    from yapcad.sdf.deferred import require_mesh
    require_mesh(sld, operation)


def _sdf_bbox(sld):
    """A field-authored solid's bounds, from its tree, or ``[]``.

    Raises for a solid whose mesh is deferred *and* whose field is
    unbounded: there is no mesh to fall back on, and returning an empty box
    would be read as "no extent" rather than "could not say".
    """
    import math

    from yapcad.construction import get_construction
    try:
        record = get_construction(sld)
    except Exception:
        return []
    from yapcad.sdf.node import from_construction, is_sdf_construction
    if not is_sdf_construction(record):
        return []
    node = from_construction(record)
    if node is None:
        return []
    lo, hi = node.bounds
    if all(math.isfinite(v) for v in (*lo, *hi)):
        return [point(lo[0], lo[1], lo[2]), point(hi[0], hi[1], hi[2])]
    from yapcad.sdf.deferred import is_deferred
    if is_deferred(sld):
        raise ValueError(
            "solidbbox: this solid's mesh is deferred and its field is "
            "unbounded, so there is nothing to measure. Give the field "
            "explicit bounds, or yapcad.sdf.realize(solid) first."
        )
    return []


def _follow_sdf(original, transformed, matrix):
    """Let an SDF-authored solid's tree follow a transform of the solid.

    The surfaces have already moved; this wraps the construction tree in the
    matching transform so the authoritative definition moves with them (see
    :mod:`yapcad.sdf.sync`).  A cheap no-op for every other solid, and the
    SDF subsystem is only imported when there is a tree to follow.
    """
    record = original[3] if len(original) > 3 else None
    if not (isinstance(record, list) and record and record[0] == 'sdf'):
        return
    from yapcad.sdf.sync import follow_transform
    follow_transform(original, transformed, matrix)


def _matrix_rows(mat):
    """Row-major 4x4 nested lists from an xform.Matrix, honouring transpose."""
    return [[mat.get(i, j) for j in range(4)] for i in range(4)]


def translatesolid(x,delta):
    if not issolid(x):
        raise ValueError('bad solid passed to translatesolid')
    s2 = deepcopy(x)
    surfs = []
    for s in x[1]:
        surfs.append(translatesurface(s,delta))
    s2[1] = surfs
    try:
        from yapcad.brep import translate_brep_solid
        translate_brep_solid(s2, delta)
    except ImportError:
        pass
    try:
        from yapcad.native_brep import translate_native_brep
        translate_native_brep(s2, delta)
    except ImportError:
        pass
    _follow_sdf(x, s2, [[1, 0, 0, delta[0]], [0, 1, 0, delta[1]],
                        [0, 0, 1, delta[2]], [0, 0, 0, 1]])
    return s2

def rotatesolid(x,ang,cent=point(0,0,0),axis=point(0,0,1.0),mat=False):
    if not issolid(x):
        raise ValueError('bad solid passed to rotatesolid')
    s2 = deepcopy(x)
    surfs=[]
    for s in x[1]:
        surfs.append(rotatesurface(s,ang,cent=cent,axis=axis,mat=mat))
    s2[1] = surfs
    try:
        from yapcad.brep import rotate_brep_solid
        rotate_brep_solid(s2, ang, cent, axis)
    except ImportError:
        pass
    try:
        from yapcad.native_brep import rotate_native_brep
        rotate_native_brep(s2, ang, cent, axis)
    except ImportError:
        pass
    if not close(ang, 0.0):
        rot = mat
        if not rot:
            # The same matrix rotatesurface builds, so tree and mesh agree.
            rot = xform.Rotation(axis, ang)
            if not vclose(cent, point(0, 0, 0)):
                rot = xform.Translation(cent).mul(rot).mul(
                    xform.Translation(cent, inverse=True))
        _follow_sdf(x, s2, _matrix_rows(rot))
    return s2

def transformsolid(x, mat):
    """Return a copy of solid ``x`` moved by the rigid 4x4 ``mat``.

    For a change of frame that is not a single axis rotation -- placing a
    part onto a surface given by a normal and an up direction, say.  Unlike
    transforming the vertex lists by hand, this keeps every representation
    of the solid in step: the mesh, any OCC or native BREP, and an SDF
    construction tree, which is what ``realize`` and the field queries read.
    A copied record that described the solid before the move would silently
    put those back where the solid used to be.

    ``mat`` is an ``xform.Matrix`` whose linear part must be a proper
    rotation (orthonormal, determinant +1), optionally with a translation.
    Mirrors and scales change winding or normal lengths; use
    ``mirrorsolid`` and ``scalesolid`` for those.
    """
    if not issolid(x):
        raise ValueError('bad solid passed to transformsolid')
    if not isinstance(mat, xform.Matrix):
        raise ValueError('transformsolid requires an xform.Matrix')
    rows = _matrix_rows(mat)
    lin = [r[:3] for r in rows[:3]]
    for i in range(3):
        for j in range(3):
            d = sum(lin[k][i] * lin[k][j] for k in range(3))
            if abs(d - (1.0 if i == j else 0.0)) > 1e-9:
                raise ValueError('transformsolid requires a rigid transform; '
                                 'the matrix scales or shears')
    det = (lin[0][0] * (lin[1][1] * lin[2][2] - lin[1][2] * lin[2][1])
           - lin[0][1] * (lin[1][0] * lin[2][2] - lin[1][2] * lin[2][0])
           + lin[0][2] * (lin[1][0] * lin[2][1] - lin[1][1] * lin[2][0]))
    if det < 0.0:
        raise ValueError('transformsolid requires a proper rotation; the '
                         'matrix mirrors, so use mirrorsolid')
    if any(abs(rows[3][j] - (0.0, 0.0, 0.0, 1.0)[j]) > 1e-12 for j in range(4)):
        raise ValueError('transformsolid requires an affine matrix')

    s2 = deepcopy(x)
    surfs = []
    for s in x[1]:
        t = deepcopy(s)
        t[1] = [mat.mul(point(v)) for v in s[1]]
        # Normals have w=0, so the translation column leaves them alone.
        t[2] = [mat.mul(vect(n[0], n[1], n[2], 0.0)) for n in s[2]]
        surfs.append(t)
    s2[1] = surfs
    try:
        from yapcad.brep import apply_matrix_to_brep_solid
        apply_matrix_to_brep_solid(s2, mat)
    except ImportError:
        pass
    try:
        from yapcad.native_brep import (native_brep_from_solid,
                                        transform_topology_graph,
                                        attach_native_brep_to_solid)
        graph = native_brep_from_solid(s2)
        if graph is not None:
            transform_topology_graph(graph, lambda p: mat.mul(point(p)))
            attach_native_brep_to_solid(s2, graph)
    except ImportError:
        pass
    _follow_sdf(x, s2, rows)
    return s2

def mirrorsolid(x,plane,preserveNormal=True):
    if not issolid(x):
        raise ValueError('bad solid passed to mirrorsolid')
    s2 = deepcopy(x)
    surfs=[]
    for s in x[1]:
        surf = mirrorsurface(s,plane)
        if preserveNormal and False:
            surf = reversesurface(surf)
        surfs.append(surf)
    s2[1] = surfs
    try:
        from yapcad.brep import mirror_brep_solid
        mirror_brep_solid(s2, plane)
    except ImportError:
        pass
    try:
        from yapcad.native_brep import mirror_native_brep
        mirror_native_brep(s2, plane)
    except ImportError:
        pass
    flip = {'yz': 0, 'xz': 1, 'xy': 2}.get(plane)
    if flip is not None:
        reflect = [[1, 0, 0, 0], [0, 1, 0, 0], [0, 0, 1, 0], [0, 0, 0, 1]]
        reflect[flip][flip] = -1
        _follow_sdf(x, s2, reflect)
    return s2

def scalesolid(x, sx=1.0, sy=False, sz=False, cent=point(0,0,0)):
    """Return a scaled copy of the solid.

    Parameters
    ----------
    x : solid
        The solid to scale.
    sx : float
        Scale factor for x-axis, or uniform scale if sy and sz are False.
    sy : float or False
        Scale factor for y-axis, or False for uniform scaling.
    sz : float or False
        Scale factor for z-axis, or False for uniform scaling.
    cent : point
        Center point for scaling. Default is origin.

    Returns
    -------
    solid
        A scaled copy of the input solid.

    Notes
    -----
    BREP data is only scaled for uniform scaling (sx == sy == sz).
    Non-uniform scaling scales the mesh and removes any BREP representation,
    which cannot follow it and would otherwise go stale.
    """
    if not issolid(x):
        raise ValueError('bad solid passed to scalesolid')
    if sy is False and sz is False:
        sy = sz = sx
    if vclose(point(sx, sy, sz), point(1.0, 1.0, 1.0)):
        return deepcopy(x)

    s2 = deepcopy(x)
    surfs = []
    for s in x[1]:
        surfs.append(scalesurface(s, sx, sy, sz, cent))
    s2[1] = surfs

    # BREP scaling only supports uniform scale
    is_uniform = close(sx, sy) and close(sy, sz)
    if not is_uniform:
        # The BREP hooks cannot follow a non-uniform scale, and a BREP left
        # attached is still read as authoritative -- by STEP export and by
        # the package writer -- so it would silently describe the unscaled
        # part.  Drop it rather than keep a representation that disagrees
        # with the mesh.
        try:
            from yapcad.brep import _clear_brep_data
            _clear_brep_data(s2)
        except ImportError:
            pass
        try:
            from yapcad.native_brep import clear_native_brep
            clear_native_brep(s2)
        except ImportError:
            pass
    if is_uniform:
        try:
            from yapcad.brep import scale_brep_solid
            scale_brep_solid(s2, sx, cent)
        except ImportError:
            pass
        try:
            from yapcad.native_brep import scale_native_brep
            scale_native_brep(s2, sx, cent)
        except ImportError:
            pass

    # Scale about ``cent``: p' = cent + S (p - cent).  The tree follows a
    # non-uniform scale exactly, even though the BREP cannot and has already
    # been dropped above.
    _follow_sdf(x, s2, [[sx, 0, 0, cent[0] - sx * cent[0]],
                        [0, sy, 0, cent[1] - sy * cent[1]],
                        [0, 0, sz, cent[2] - sz * cent[2]],
                        [0, 0, 0, 1]])
    return s2

def _point_to_key(p):
    """
    Convert a point to a hashable key for edge/vertex identification.
    Uses rounded coordinates to handle floating point precision issues.
    """
    # Round to a reasonable precision to handle floating point comparison
    return (round(p[0] / epsilon) * epsilon,
            round(p[1] / epsilon) * epsilon,
            round(p[2] / epsilon) * epsilon)

def _canonical_edge_key(p1, p2):
    """
    Create a canonical edge key from two points.
    Returns tuple of keys in sorted order so (p1,p2) and (p2,p1) map to same edge.
    """
    k1 = _point_to_key(p1)
    k2 = _point_to_key(p2)
    return (min(k1, k2), max(k1, k2))

def issolidclosed(x):
    """
    Check if solid x is topologically closed.

    A solid is closed if and only if every edge is shared by exactly two
    faces across all surfaces. This ensures no holes or gaps exist in the
    solid's boundary.

    The function analyzes face adjacency by:
    1. Setting aside degenerate faces -- those
       :func:`yapcad.geometry_utils.triangle_normal` has no normal for --
       since no consumer can use them
    2. Building a global edge map using vertex positions (not indices)
    3. Counting how many faces share each edge
    4. Verifying that every edge is shared by exactly 2 faces

    Args:
        x: A solid data structure

    Returns:
        True if the solid is topologically closed, False otherwise

    Raises:
        ValueError: if x is not a valid solid

    Example:
        >>> from yapcad.geom3d_util import prism, sphere
        >>> cube = prism(2, 2, 2)
        >>> issolidclosed(cube)
        True
    """
    # First verify this is a valid solid
    if not issolid(x, fast=False):
        raise ValueError('invalid solid passed to issolidclosed')

    _require_mesh(x, 'issolidclosed')
    surfaces = x[1]

    # Empty solid is trivially closed
    if not surfaces:
        return True

    # Build a global edge map across all surfaces
    # Key: canonical edge tuple (point_key1, point_key2)
    # Value: count of faces that share this edge
    global_edge_count = {}

    from yapcad.geometry_utils import degenerate_faces

    for surf_idx, surf in enumerate(surfaces):
        faces = surf[3]
        vertices = surf[1]

        for face_idx, face in enumerate(faces):
            if len(face) != 3:
                raise ValueError(f'non-triangular face in surface {surf_idx}, face {face_idx}')

        # A face with no meaningful normal is dropped or mishandled by every
        # consumer -- renderers, slicers, STL readers -- so it cannot be
        # what closes the solid.  Counting it here once let a mesh held
        # together only by zero-area faces pass as closed (#85).
        skip = degenerate_faces(vertices, faces) if faces else []

        # Process each face in this surface
        for face_idx, face in enumerate(faces):
            if skip[face_idx]:
                continue

            # Get the three vertex positions
            p0 = vertices[face[0]]
            p1 = vertices[face[1]]
            p2 = vertices[face[2]]

            # Extract the three edges of this triangular face
            edges = [
                _canonical_edge_key(p0, p1),
                _canonical_edge_key(p1, p2),
                _canonical_edge_key(p2, p0)
            ]

            # Count this face's contribution to each edge
            for edge in edges:
                if edge not in global_edge_count:
                    global_edge_count[edge] = 0
                global_edge_count[edge] += 1

    # Check that every edge is shared by exactly 2 faces
    for edge, count in global_edge_count.items():
        if count != 2:
            return False

    return True

def volumeof(x):
    """
    Calculate the volume enclosed by a solid.

    Uses the divergence theorem to compute volume from the surface triangulation.
    For each triangular face with vertices (p0, p1, p2), the signed volume
    contribution is: V_i = (1/6) * dot(p0, cross(p1-p0, p2-p0))

    The total volume is the sum of absolute values of all face contributions.

    Args:
        x: A solid data structure (must be topologically closed)

    Returns:
        float: The volume of the solid (always non-negative)

    Raises:
        ValueError: if x is not a valid solid or is not closed

    Example:
        >>> from yapcad.geom3d_util import prism
        >>> cube = prism(2, 2, 2)
        >>> abs(volumeof(cube) - 8.0) < 0.001
        True
    """
    # Verify this is a valid, closed solid
    if not issolid(x, fast=False):
        raise ValueError('invalid solid passed to volumeof')

    _require_mesh(x, 'volumeof')
    if not issolidclosed(x):
        raise ValueError('solid must be topologically closed to compute volume')

    surfaces = x[1]

    # Handle empty solid - check for BREP data first
    if not surfaces:
        try:
            from yapcad.brep import brep_from_solid, occ_available
            if occ_available():
                brep = brep_from_solid(x)
                if brep:
                    from OCC.Core.GProp import GProp_GProps
                    from OCC.Core.BRepGProp import brepgprop
                    props = GProp_GProps()
                    brepgprop.VolumeProperties(brep.shape, props)
                    return abs(props.Mass())
        except ImportError:
            pass
        return 0.0

    total_volume = 0.0

    # Accumulate signed volume contributions from all faces
    for surf in surfaces:
        vertices = surf[1]
        faces = surf[3]

        for face in faces:
            if len(face) != 3:
                raise ValueError('non-triangular face encountered')

            # Get the three vertices of this face and normalise to w=1 if needed
            p0 = point(vertices[face[0]])
            p1 = point(vertices[face[1]])
            p2 = point(vertices[face[2]])

            # Compute vectors from p0 to other vertices
            v1 = sub(p1, p0)
            v2 = sub(p2, p0)

            # Signed volume contribution: (1/6) * dot(p0, cross(v1, v2))
            # This is the volume of the tetrahedron formed by the origin
            # and the three face vertices
            cross_product = cross(v1, v2)
            signed_volume = dot(p0, cross_product) / 6.0

            total_volume += signed_volume

    # Return absolute value (orientation might cause negative result)
    return abs(total_volume)

def _surface_signed_volume(surf):
    """Signed volume contributed by a surface, via the divergence theorem.

    Positive when the surface's faces wind outward (a bounding shell),
    negative when they wind inward (a cavity).
    """
    vertices = surf[1]
    total = 0.0
    for face in surf[3]:
        if len(face) != 3:
            raise ValueError('non-triangular face encountered')
        p0 = point(vertices[face[0]])
        p1 = point(vertices[face[1]])
        p2 = point(vertices[face[2]])
        total += dot(p0, cross(sub(p1, p0), sub(p2, p0))) / 6.0
    return total


def _brep_props(x, kind):
    """Global properties of a solid that carries BREP data and no mesh.

    Mirrors the fallback ``volumeof`` uses for a surface-less solid: a
    BREP-only solid is not empty, so answering from its empty surface list
    would be wrong.  Returns ``None`` when there is no BREP to ask (no OCC,
    or genuinely nothing there).  ``kind`` is ``'volume'`` or ``'surface'``.
    """
    try:
        from yapcad.brep import brep_from_solid, occ_available
        if not occ_available():
            return None
        brep = brep_from_solid(x)
        if not brep:
            return None
        from OCC.Core.GProp import GProp_GProps
        from OCC.Core.BRepGProp import brepgprop
    except ImportError:
        return None
    props = GProp_GProps()
    if kind == 'volume':
        brepgprop.VolumeProperties(brep.shape, props)
    else:
        brepgprop.SurfaceProperties(brep.shape, props)
    return props


def _triangle_frame(vertices, face):
    """Points and the (unnormalised) winding cross product of a triangle.

    The cross product's direction is the outward normal for yapCAD's
    counter-clockwise winding, and its magnitude is twice the area.
    """
    if len(face) != 3:
        raise ValueError('non-triangular face encountered')
    p0 = point(vertices[face[0]])
    p1 = point(vertices[face[1]])
    p2 = point(vertices[face[2]])
    return p0, p1, p2, cross(sub(p1, p0), sub(p2, p0))


def surface_area(x):
    """Area of a surface, or the total surface area of a solid.

    A solid's area is the sum over its surfaces, so internal void shells
    count -- that is the area a coating or a heat-transfer calculation sees.
    A solid whose mesh is deferred is refused rather than reported as zero;
    a solid with no surfaces but BREP data is measured from the BREP; a
    genuinely empty solid has area 0.

    Example:
        >>> from yapcad.geom3d_util import prism
        >>> abs(surface_area(prism(2, 2, 2)) - 24.0) < 1e-9
        True
    """
    if issurface(x):
        return surfacearea(x)
    if not issolid(x):
        raise ValueError('surface_area requires a surface or a solid')
    _require_mesh(x, 'surface_area')
    if not x[1]:
        props = _brep_props(x, 'surface')
        return abs(props.Mass()) if props is not None else 0.0
    return sum(surfacearea(s) for s in x[1])


def surface_center(s):
    """Area-weighted centroid of a surface's triangles.

    This is the centre of the *sheet*, not of any volume it bounds: for a
    planar face it is the face centroid, and for a closed shell it is the
    centroid of the shell's skin.  Unlike ``center`` it does not depend on
    how the bounding box happens to sit, and unlike a vertex average it does
    not drift toward densely tessellated regions.

    Raises ``ValueError`` for a surface with no area.
    """
    if not issurface(s):
        raise ValueError('surface_center requires a surface')
    vertices = s[1]
    total = 0.0
    acc = [0.0, 0.0, 0.0]
    for face in s[3]:
        p0, p1, p2, cp = _triangle_frame(vertices, face)
        a = mag(cp) / 2.0
        total += a
        for k in range(3):
            acc[k] += a * (p0[k] + p1[k] + p2[k]) / 3.0
    if total <= 0.0:
        raise ValueError('surface_center: surface has no area')
    return point(acc[0] / total, acc[1] / total, acc[2] / total)


def surface_normal(s):
    """Area-weighted mean outward normal of a surface, normalised.

    Computed from triangle winding rather than the stored vertex normals,
    which are shading data and may be smoothed.  For a planar face it is the
    face normal.  For a curved patch it is the mean direction the patch
    faces.  A closed shell faces every way at once, and its net normal is
    zero; that case raises ``ValueError`` rather than returning an arbitrary
    direction, as does a surface with no area.
    """
    if not issurface(s):
        raise ValueError('surface_normal requires a surface')
    vertices = s[1]
    acc = [0.0, 0.0, 0.0]
    area2 = 0.0
    for face in s[3]:
        _, _, _, cp = _triangle_frame(vertices, face)
        area2 += mag(cp)
        for k in range(3):
            acc[k] += cp[k]
    if area2 <= 0.0:
        raise ValueError('surface_normal: surface has no area')
    length = math.sqrt(acc[0]**2 + acc[1]**2 + acc[2]**2)
    # The net normal of a closed shell cancels to round-off; anything below
    # a part in 10^9 of the total area is that, not a direction.
    if length <= 1e-9 * area2:
        raise ValueError('surface_normal: surface is closed or faces every '
                         'way at once, so it has no mean normal')
    return vect(acc[0] / length, acc[1] / length, acc[2] / length, 0.0)


def centroidof(x):
    """Volume centroid (centre of mass at uniform density) of a closed solid.

    Uses the divergence theorem on the triangulation, the same construction
    as ``volumeof``: each triangle and the origin span a tetrahedron of
    signed volume ``V_i``, whose centroid is ``(p0 + p1 + p2) / 4``, and the
    solid's centroid is ``sum(V_i * c_i) / sum(V_i)``.  Inward-wound void
    shells contribute negative volume, so a hollow solid comes out right.
    Unlike a vertex average, the result does not depend on the tessellation.

    Refuses rather than guessing: a deferred solid raises
    ``DeferredMeshError``, and an open, empty or zero-volume solid raises
    ``ValueError``, since none of them has a centroid to report.

    Example:
        >>> from yapcad.geom3d_util import prism
        >>> c = centroidof(translatesolid(prism(2, 2, 2), point(5, 0, 0)))
        >>> [round(v, 9) for v in c[:3]]
        [5.0, 0.0, 0.0]
    """
    if not issolid(x, fast=False):
        raise ValueError('invalid solid passed to centroidof')
    _require_mesh(x, 'centroidof')
    if not x[1]:
        props = _brep_props(x, 'volume')
        if props is not None and abs(props.Mass()) > 0.0:
            c = props.CentreOfMass()
            return point(c.X(), c.Y(), c.Z())
        raise ValueError('centroidof: the solid is empty, so its centroid '
                         'is undefined')
    if not issolidclosed(x):
        raise ValueError('centroidof: solid must be topologically closed '
                         'to compute a volume centroid')
    total = 0.0
    gross = 0.0
    acc = [0.0, 0.0, 0.0]
    for surf in x[1]:
        vertices = surf[1]
        for face in surf[3]:
            p0, p1, p2, cp = _triangle_frame(vertices, face)
            v = dot(p0, cp) / 6.0
            total += v
            gross += abs(v)
            for k in range(3):
                acc[k] += v * (p0[k] + p1[k] + p2[k]) / 4.0
    # Judged relative to the tetrahedra themselves, so the test does not
    # depend on model units.
    if abs(total) <= 1e-12 * gross:
        raise ValueError('centroidof: solid has zero volume, so its '
                         'centroid is undefined')
    return point(acc[0] / total, acc[1] / total, acc[2] / total)


def vertex_centroid(x):
    """Mean of a solid's mesh vertices.

    A cheap estimate, and what the DSL ``centroid()`` builtin returned before
    it computed the volume centroid.  It is biased toward densely tessellated
    regions -- a cylinder's rim pulls it -- and changes with mesh resolution,
    so prefer ``centroidof`` unless you need to reproduce old results.

    Refuses a deferred solid, and raises ``ValueError`` for one with no
    vertices, rather than reporting the origin.
    """
    if not issolid(x):
        raise ValueError('invalid solid passed to vertex_centroid')
    _require_mesh(x, 'vertex_centroid')
    acc = [0.0, 0.0, 0.0]
    n = 0
    for surf in x[1]:
        for v in surf[1]:
            for k in range(3):
                acc[k] += float(v[k])
            n += 1
    if n == 0:
        raise ValueError('vertex_centroid: the solid has no vertices, so '
                         'its centroid is undefined')
    return point(acc[0] / n, acc[1] / n, acc[2] / n)


def solid_shells(x):
    """Partition a solid's surfaces into connected shells, outer and void.

    yapCAD mesh solids do not store voids separately: a cavity is simply a
    shell whose faces wind inward, which is why ``volumeof`` already returns
    the correct answer for a hollow solid.  This function recovers that
    structure on demand, so consumers that genuinely need the outer/inner
    partition (STEP export, FEA meshing, SDF meshing) can derive it from the
    single source of truth rather than from a slot that can drift out of sync
    with the geometry.

    Surfaces are grouped into shells by shared edges, using the same
    position-based edge keys as ``issolidclosed``.  Each group's orientation
    is then read from its signed volume.

    Args:
        x: A solid data structure.

    Returns:
        ``(outer_shells, void_shells)``, where each is a list of shells and
        each shell is a list of surfaces.  Shells appear in the order their
        first surface appears in the solid, making the result deterministic.

    Raises:
        ValueError: if ``x`` is not a valid solid.

    Notes:
        Classification is only meaningful for a closed shell, so an open
        group is always reported as outer -- an open surface cannot bound a
        cavity.  Granularity is the surface, not the triangle: a solid whose
        entire boundary arrived as one surface (the usual shape of an OCC
        tessellation) yields a single outer shell even when it has cavities.
        Callers that need triangle-level partitioning must do their own
        connectivity analysis.

    Example:
        >>> from yapcad.geom3d_util import prism
        >>> outer = prism(4, 4, 4)[1]
        >>> inner = [reversesurface(s) for s in prism(2, 2, 2)[1]]
        >>> shells, voids = solid_shells(solid(outer + inner))
        >>> len(shells), len(voids)
        (1, 1)
    """
    if not issolid(x, fast=False):
        raise ValueError('invalid solid passed to solid_shells')

    _require_mesh(x, 'solid_shells')
    surfaces = x[1]
    if not surfaces:
        return [], []

    # Map each edge to the surfaces that touch it, and count face uses so we
    # can tell whether a completed group is closed.
    edge_surfaces = {}
    edge_uses = {}
    for idx, surf in enumerate(surfaces):
        vertices = surf[1]
        for face in surf[3]:
            if len(face) != 3:
                raise ValueError(f'non-triangular face in surface {idx}')
            p0 = vertices[face[0]]
            p1 = vertices[face[1]]
            p2 = vertices[face[2]]
            for edge in (_canonical_edge_key(p0, p1),
                         _canonical_edge_key(p1, p2),
                         _canonical_edge_key(p2, p0)):
                edge_surfaces.setdefault(edge, set()).add(idx)
                edge_uses[edge] = edge_uses.get(edge, 0) + 1

    # Union-find over surfaces joined by a shared edge.
    parent = list(range(len(surfaces)))

    def find(i):
        while parent[i] != i:
            parent[i] = parent[parent[i]]
            i = parent[i]
        return i

    def union(i, j):
        ri, rj = find(i), find(j)
        if ri != rj:
            parent[max(ri, rj)] = min(ri, rj)

    for touching in edge_surfaces.values():
        members = sorted(touching)
        for other in members[1:]:
            union(members[0], other)

    # Group surface indices by root, ordered by first appearance.
    groups = {}
    for idx in range(len(surfaces)):
        groups.setdefault(find(idx), []).append(idx)

    outer_shells = []
    void_shells = []
    for root in sorted(groups):
        member_indices = groups[root]
        member_set = set(member_indices)
        shell = [surfaces[i] for i in member_indices]

        closed = all(
            count == 2
            for edge, count in edge_uses.items()
            if edge_surfaces[edge] & member_set
        )
        signed = sum(_surface_signed_volume(surf) for surf in shell)

        if closed and signed < 0.0:
            void_shells.append(shell)
        else:
            outer_shells.append(shell)

    return outer_shells, void_shells


def normfunc(tri):
    """
    utility funtion to compute normals for a flat facet triangle
    """
    v1 = sub(tri[1],tri[0])
    v2 = sub(tri[2],tri[1])
    d = cross(v1,v2)
    n = scale3(d,1.0/mag(d))
    n[3] = 0.0 # direction vectors lie in the w=0 hyperplane
    return n,n,n

def addTri2Surface(tri,s,check=False,nfunc=normfunc):
    """
    Add triangle ``tri`` (a list of three points) to a surface ``s``,
    returning the updated surface.  *NOTE:* There is no enforcement of
    contiguousness or coplainarity -- this function will add any triangle.
    """

    def addVert(p,n,vrts,nrms):
        for i in range(len(vrts)):
            if vclose(p,vrts[i]):
                return i,vrts,nrms
        vrts.append(p)
        nrms.append(n)
        return len(vrts)-1,vrts,nrms

    if check and (not issurface(s) or not istriangle(tri)):
        raise ValueError(f'bad arguments to addTri2Surface({tri},{s})')
    
    vrts = s[1]
    nrms = s[2]
    faces = s[3]
    boundary = s[4]
    holes = s[5]

    n1,n2,n3 = nfunc(tri)
    i1,vrts,nrms = addVert(tri[0],n1,vrts,nrms)
    i2,vrts,nrms = addVert(tri[1],n2,vrts,nrms)
    i3,vrts,nrms = addVert(tri[2],n3,vrts,nrms)
    faces.append([i1,i2,i3])

    return ['surface',vrts,nrms,faces,boundary,holes]


def surfacearea(surf):
    """
    given a surface, return the surface area
    """
    area = 0.0
    vertices = surf[1]
    faces= surf[3]
    for f in faces:
        area += triarea(vertices[f[0]],
                        vertices[f[1]],
                        vertices[f[2]])

    return area

def surf2lines(surf):
    """
    convert a surface representation to a non-redundant set of lines
    for line-based rendering purposes
    """
    
    drawn = []

    verts = surf[1]
    norms = surf[2]
    faces = surf[3]

    lines = []

    def inds2key(i1,i2):
        if i1 <= i2:
            return f"{i1}-{i2}"
        else:
            return f"{i2}-{i1}"

    def addLine(i1,i2,lines):
        key = inds2key(i1,i2)
        if not key in drawn:
            lines.append(line(verts[i1],
                              verts[i2]))
            drawn.append(key)
        return lines
    
    for f in faces:
        lines = addLine(f[0],f[1],lines)
        lines = addLine(f[1],f[2],lines)
        lines = addLine(f[2],f[0],lines)

    return lines
    
def poly2surface(ply,holepolys=[],minlen=0.5,minarea=0.0001,
                 checkclosed=False,basis=None):

    """Given ``ply``, a coplanar polygon, return the triangulated surface
    representation of that polygon and its boundary.  If ``holepolys``
    is not the empty list, treat each polygon in that list as a hole
    in ``ply``.  If ``checkclosed`` is true, make sure ``ply`` and all
    members of ``holepolys`` are a vaid, closed, coplanar polygons.
    if ``box`` exists, use it as the bounding box.

    if ``basis`` exists, use it as the planar coordinate basis to
    transform the poly into the z=0 plane.

    Returns surface and boundary

    """

    if len(ply) < 3:
        raise ValueError(f'poly must be at least length 3, got {len(ply)}')

    if not basis:
        v0 = sub(ply[1],ply[0])
        v1 = None
        for i in range(2,len(ply)):
            v1 = sub(ply[i],ply[1])
            if mag(cross(v0,v1)) > epsilon:
                break
        if not v1:
            raise ValueError(f'degenerate poly passed to poly2surface')
        basis = tri2p0n([ply[0],ply[1],ply[i]],basis=True)

    ply2 = list(map(lambda x: basis[2].mul(x),ply))
    holes2 = []
    for hole in holepolys:
        holes2.append(list(map(lambda x: basis[2].mul(x), hole)))

    surf,bnd = poly2surfaceXY(ply2,holes2,minlen,minarea,checkclosed)

    verts2 = list(map(lambda x: basis[3].mul(x),surf[1]))
    norm2 = list(map(lambda x: basis[3].mul([x[0],x[1],x[2],0]),surf[2]))
    bnd2 = list(map(lambda x: basis[3].mul(x),bnd))

    surf[1]=verts2
    surf[2]=norm2

    return surf,bnd2

def poly2surfaceXY(ply,holepolys=[],minlen=0.5,minarea=0.0,
                   checkclosed=False,box=None):
    """Given ``ply``, return a triangulated XY surface (holes supported)."""

    if checkclosed:
        polys = holepolys + [ply]
        if not isgeomlistXYPlanar(polys):
            raise ValueError('non-XY-coplanar arguments')
        for p in polys:
            if not ispolygonXY(p):
                raise ValueError(f'{p} is not a closed polygon')

    if not box:
        box = bbox(ply)

    def _normalize_loop(poly):
        # Drop consecutive near-duplicates exactly as the triangulator
        # does, so the boundary and the triangles share one vertex set.
        pts = []
        for p in poly:
            q = point(p)
            if pts and abs(pts[-1][0] - q[0]) <= epsilon \
                    and abs(pts[-1][1] - q[1]) <= epsilon:
                continue
            pts.append(q)
        if len(pts) > 1 and abs(pts[0][0] - pts[-1][0]) <= epsilon \
                and abs(pts[0][1] - pts[-1][1]) <= epsilon:
            pts.pop()
        return pts

    outer_loop = _normalize_loop(ply)
    if len(outer_loop) < 3:
        raise ValueError('degenerate polygon passed to poly2surfaceXY')

    hole_loops = [_normalize_loop(loop) for loop in holepolys]

    triangles = triangulate_polygon([(p[0], p[1]) for p in outer_loop],
                                    [[(q[0], q[1]) for q in loop]
                                     for loop in hole_loops])

    def makeboundary(poly,vertices,normals):
        bndry = []
        i = len(vertices)
        for p in poly:
            vertices.append(point(p))
            normals.append([0,0,1,0])
            bndry.append(i)
            i+=1
        return bndry,vertices,normals

    vrts=[]
    nrms=[]
    faces=[]
    boundary=[]
    holes=[]

    boundary,vrts,nrms = makeboundary(outer_loop,vrts,nrms)
    for loop in hole_loops:
        hole,vrts,nrms = makeboundary(loop,vrts,nrms)
        holes.append(hole)

    surf=['surface',vrts,nrms,faces,boundary,holes]

    def _signed_triangle(tri):
        (x1,y1),(x2,y2),(x3,y3) = tri
        return ((x2 - x1)*(y3 - y1) - (x3 - x1)*(y2 - y1)) / 2.0

    outer_area = sum(outer_loop[i][0]*outer_loop[(i+1)%len(outer_loop)][1]
                     - outer_loop[(i+1)%len(outer_loop)][0]*outer_loop[i][1]
                     for i in range(len(outer_loop)))
    orientation = 1 if outer_area >= 0 else -1

    for tri in triangles:
        tri_points = [point(x, y, 0, 1) for (x, y) in tri]
        area = _signed_triangle(tri)
        if area * orientation < 0:
            tri_points[1], tri_points[2] = tri_points[2], tri_points[1]
            area = -area
        if abs(area) > minarea:
            surf = addTri2Surface(tri_points,surf,
                                  nfunc=lambda x: ([0,0,1,0],
                                                   [0,0,1,0],
                                                   [0,0,1,0]))

    return surf,[]

### updated, surface- and solid-aware generalized geometry functions

# length -- scalar length doesn't make sense for sufface or solid

geom_center = center
def center(x):
    """Return the point corresponding to the center of surface, solid, or
    figure x.

    """
    if issurface(x):
        box = surfacebbox(x)
        return scale3(add(box[0],box[1]),0.5)
    elif issolid(x):
        box = solidbbox(x)
        return scale3(add(box[0],box[1]),0.5)
    else:
        return geom_center(x)

geom_bbox = bbox
def bbox(x):
    """Given a figure, surface, or solid x, return the three-dimensional
    bounding box of that entity."""
    if issolid(x):
        return solidbbox(x)
    elif issurface(x):
        return surfacebbox(x)
    else:
        return geom_bbox(x)

# sample -- doesn't make sense for surface or solid
# unsample -- doesn't make sense for surface or solid
# segment -- doesn't make sense for surface or solid
# isnsideXY -- doesn't make sense for a suface or solid

def translate(x,delta):
    """ return a translated version of the surface, solid, or figure"""
    if issolid(x):
        return translatesolid(x,delta)
    elif issurface(x):
        return translatesurface(x,delta)
    else:
        return geom_translate(x,delta)
  
def rotate(x,ang,cent=point(0,0),axis=point(0,0,1.0),mat=False):
    """ return a rotated version of the surface, solid, or figure"""
    if issolid(x):
        return rotatesolid(x,ang,cent=cent,axis=axis,mat=mat)
    elif issurface(x):
        return rotatesurface(x,ang,cent=cent,axis=axis,mat=mat)
    else:
        return geom_rotate(x,ang,cent=cent,axis=axis,mat=mat)
  

def mirror(x,plane):
    """
    return a mirrored version of a figure.  Currently, the following
    values of "plane" are allowed: 'xz', 'yz', xy'.  Generalized
    arbitrary reflection plane specification will be added in the
    future.

    NOTE: this operation will reverse the sign of the area of ``x`` if
    x is a closed polyline or geometry list
    """
    if issolid(x):
        return mirrorsolid(x,plane)
    elif issurface(x):
        return mirrorsurface(x,plane)
    else:
        return geom_mirror(x,plane)

def scale(x, sx=1.0, sy=False, sz=False, cent=point(0,0,0)):
    """Return a scaled version of the surface, solid, or figure.

    Parameters
    ----------
    x : solid, surface, or figure
        The geometry to scale.
    sx : float
        Scale factor for x-axis, or uniform scale if sy and sz are False.
    sy : float or False
        Scale factor for y-axis, or False for uniform scaling.
    sz : float or False
        Scale factor for z-axis, or False for uniform scaling.
    cent : point
        Center point for scaling. Default is origin.

    Returns
    -------
    geometry
        A scaled copy of the input geometry.
    """
    if issolid(x):
        return scalesolid(x, sx, sy, sz, cent)
    elif issurface(x):
        return scalesurface(x, sx, sy, sz, cent)
    else:
        return geom_scale(x, sx, sy, sz, cent)


