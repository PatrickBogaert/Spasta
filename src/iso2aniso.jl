# Geometry : iso2aniso - convert 2D coordinates from isotropic to anisotropic space

""" 
    ca=iso2aniso(ci,a,r)

Convert back coordinates from an isotropic space to an anisotropic space in 2D
or 3D, so that circles and spheres are converted back to ellipses and ellipsoids,
respectively. This function is applying the inverse transformation as done by 
the `aniso2iso()` function, so that angles and ratios are those specified for the 
initial transform when using `aniso2iso`.

### Arguments and returns

* ci : n by 2 or 3 array of isotropic spatial coordinates at n locations
* a : (vector of) angle(s) counted counterclockwise, with value(s) in [-90°,90°]
* r : (vector of) ratio(s) for the ellipse (ellipsoid), with value(s) >=1
* ca : n by 2 or 3 array of anisotrotropic spatial coordinates

For the 2D case :

* a : angle between horizontal axis and ellipse major axis 
* r : ratio of length for major and minor ellipse axes, with r>=1

For the 3D case :

* a : vector of angles in spherical coordinates, with a[1] and a[2] the 
  horizontal and vertical axes, respectively
* r : vector of ratios for lengths of major ellipse axis versus second/third 
  ellipse axes, with r[1] >= r[2] >=1

### Examples

* Convert the unit cercle to a 45°-tilted ellipse:
```julia-repl 
julia> a=-pi:pi/16:pi;ci=[cos.(a) sin.(a)];ca=iso2aniso(ci,45,2);
       using Plots; h=plot(ca[:,1],ca[:,2];label=false); display(h);
```

### Dates & authors

* Modified March 11, 2026 -- Created February 11, 2026
* Patrick Bogaert

""" 
function iso2aniso(ci,a,r)

    ### Do unit tests and get dimensions

    (ci,_,ndim)=UT_c("iso2aniso",ci,[])
    if ndim!==2 && ndim!==3
        @error("iso2aniso : can only handle coordinates in 2D and 3D.")
        return
    end

    ### Convert angle and ratios

    a=a*2*pi/360    # convert degrees to radians
    r=1 ./ r        # do the inverse ratio transform

    ### Do the transformation

    if ndim==2 # --- 2D Case : use a single matrix

        Rot=[ cos(a)  sin(a)    # 2D rotation matrix
            -sin(a)  cos(a)]

        ca=copy(ci)
        ca[:,2]=ca[:,2]*r       # dilatation
        ca=ca*Rot               # 2D rotation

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
        Rot=Rot2*Rot1                       # combined 3D rotation matrix

        ca=copy(ci)
        ca[:,2]=ca[:,2]*ry      # dilatation in horizontal plane
        ca[:,3]=ca[:,3]*rz      # dilatation in vertical plane
        ca=ca*Rot               # 3D rotation

    end

    return ca
end
