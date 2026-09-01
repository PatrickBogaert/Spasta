# Geometry : latlon2dist - spherical distances between locations on Earth

""" 
    D=latlon2dist(latlon1,latlon2)

Compute the matrix D of spherical (i.e., great-circle) distances between 
two sets of latitude and longitude coordinates contained in the arrays 
latlon1 and latlon2.

### Arguments and returns

* latlon1 : array (n1,2) -- latitudes and longitudes at n1 locations 
* latlon2 : array (n2,2) -- latitudes and longitudes at n2 locations 
* D : array (n1,n2) -- spherical distances (in meters)

First column in latlon1 and latlon2 are latitudes, while second column are 
longitudes. All latitudes are in decimal degrees in [-90°,90°]. All longitudes 
are in decimal degrees in [-180°,180°].

The central angles, as given by the spherical law of cosines, are first 
computed and the WGS-84 Earth radius of 6371 km is then used for converting 
them to distances. 

The function is mainly intended to be used when the area covered by the 
set of latitudes and longitudes is so large than Euclidean distances computed 
from planar projections are no longer satisfactory.

### Examples

* Compute the equatorial circumference D of the WGS-84 sphere:
```julia-repl
julia> D=2*latlon2dist([0 0],[0 180]); display(D);
```

* Same value as above by computing the polar circumference:
```julia-repl
julia> D=2*latlon2dist([-90 0],[90 0]); display(D);
```

### Dates & authors

* Modified April 23, 2026 -- Created March 12, 2026
* Patrick Bogaert

""" 
function latlon2dist(latlon1,latlon2)

    ### Convert degrees to radians

    latlon1=latlon1*2*pi/360
    latlon2=latlon2*2*pi/360

    ### Get dimensions of inputs

    n1=size(latlon1,1)
    n2=size(latlon2,1)

    ### Main section

    A=Array{Float64}(undef,n1,n2)   # initialize array of central angles
    (idx1,idx2)=pairsindex(n1,n2)   # get indexes for the loops over pairs

    for i in 1:n1
        for j in 1:n2
            #---  extract latitudes and longitudes

            lati=latlon1[idx1[i],1]         
            latj=latlon2[idx2[j],1]
            loni=latlon1[idx1[i],2]
            lonj=latlon2[idx2[j],2]
            dlon=abs(lonj-loni)

            #--- compute central angle as given by spherical law of cosines

            A[i,j]=acos(sin(lati)*sin(latj)+cos(lati)*cos(latj)*cos(dlon))
        end
    end

    r=6371000           # WGS-84 spherical radius of Earth (in meters)
    D=r*A               # Convert angle to great-circle distance

    return D
end
