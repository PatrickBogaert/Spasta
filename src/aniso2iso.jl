# Geometry : aniso2iso - convert 2D coordinates from anisotropic to isotropic space

""" 
    ci=aniso2iso(ca,a,r)

Convert coordinates from an anisotropic space to an isotropic space in 2D
or 3D, so that ellipses and ellipsoids are converted to circles and spheres,
respectively. See the `iso2aniso()` function for the inverse transformation.

See the `(cross)(co)variogram()` functions for the spatial dependence estimation
in 2D when geometric (i.e. elliptical) anisotropy estimation is suspected ; 
this function permits to transform the coordinates for negating such an 
anisotropy.

### Arguments and returns

* ca : n by 2 or 3 array of anisotropic spatial coordinates at n locations
* a : (vector of) angle(s) counted counterclockwise, with value(s) in [-90°,90°]
* r : (vector of) ratio(s) for the ellipse (ellipsoid), with value(s) >=1
* ci : n by 2 or 3 array of isotropic spatial coordinates

For the 2D case :

* a : angle between horizontal axis and ellipse major axis 
* r : ratio of length for major and minor ellipse axes, with r>=1

For the 3D case :

* a : vector of angles in spherical coordinates, with a[1] and a[2] the 
  horizontal and vertical axes, respectively
* r : vector of ratios for lengths of major ellipse axis versus second/third 
  ellipse axes, with r[1] >= r[2] >= 1

### Examples

* c==iso2aniso(aniso2iso(c)) is true up to the floating point rounding errors

### Dates & authors

* Modified March 11, 2026 -- Created February 11, 2026
* Patrick Bogaert

""" 
function aniso2iso(ca,a,r)

    ### Do unit tests and get dimensions

    (ca,_,ndim)=UT_c("aniso2iso",ca,[])
    if ndim!==2 && ndim!==3
        @error("aniso2iso : can only handle coordinates in 2D and 3D.")
        return
    end

    ### Convert angles

    a=a*2*pi/360    # convert degrees to radians
    a=-a            # rotate with opposite angles

    ### Do the transformation

    if ndim==2 # --- 2D Case : use a single matrix

        Rot=[ cos(a)  sin(a)    # 2D rotation matrix
            -sin(a)  cos(a)]

        ci=copy(ca)
        ci=ci*Rot               # rotation
        ci[:,2]=ci[:,2]*r       # contraction

    else  # --- 3D Case : use a single matrix

        phi=a[1]
        theta=a[2]
        ry=r[1]
        rz=r[2]

        Rot1=[ cos(phi)   sin(phi)  0       # horizontal 2D rotation matrix
              -sin(phi)   cos(phi)  0
               0          0         1]
        Rot2=[ cos(theta)  0  sin(theta)    # vertical 2D rotation matrix
               0           1  0
              -sin(theta)  0  cos(theta)]
        Rot=Rot1*Rot2                       # combined 3D rotation matrix

        ci=copy(ca)
        ci=ci*Rot               # 3D rotation
        ci[:,2]=ci[:,2]*ry      # dilatation in horizontal plane
        ci[:,3]=ci[:,3]*rz      # dilatation in vertical plane

    end

    return ci
end