# Geometry : utm - Universal Transverse Mercator (UTM) projection

"""
    c=utm(latlon)

Generic conversion of latitude and longitude coordinates to planar Cartesian 
coordinates using the Universal Transverse Mercator (UTM) projection.

Adapted from [1] by using the formula of the transverse Mercator projection 
for the sphere with the WGS-84 Earth radius of 6371 km and a scaling factor 
of 0.9996. 

### Arguments and returns

* latlon : array (n,2) -- latitudes and longitudes at n locations (in decimal degrees) 
* c : array (n,2) -- Eastings and Northings coordinates (in meters)

First column in latlon are latitudes in [-90°,90°], while second column are 
longitudes in [-180°,180°].

First colunn in c are Eastings, while second column are Northings. By convention, 
Easting at the central meridian of the UTM zone is 500e3 meters. For the part 
of the UTM zone in the North hemisphere, Northing at equator is 0 meters, while 
it is 10e6 meters in the South hemisphere. The UTM zone and hemisphere are 
identified from the mean values of longitudes and latitudes, respectively.

Do note that modified UTM zones 31N to 37N above 56°, 64° and 72° latitude are 
not handled, so that these UTM zones are processed like any other one. If needed,
do refer to dedicated libraries for these cases and for higher accuracy based on 
more elaborate formulas (ellipsoid, grid-to-ground scale factor, etc.). 

As far as distances and relative (not absolute) coordinates are involved, 
the quality of the sphere approximation is deemed sufficient. Using the `coord2dist` 
function with these UTM projected latitudes and longitudes and comparing with 
results from the `latlon2dist()` function, the relative error for the distance 
is below 1e-4 for a latitude difference of 1° at the equator.

### Examples

* UTM coordinates of the Atomium in Brussels, Belgium:
```julia-repl 
julia> c=utm([50.890163106 4.337998648]); display(c);
```

### References

* [1] Snyder, J. P. Map Projections -- A Working Manual. U. S. Geological Survey 
  Professional Paper 1395. Washington, DC: U. S. Government Printing Office, 
  pp. 58-60, 1987.

### Dates & authors

* Modified April 24, 2026 -- Created March 11, 2026
* Patrick Bogaert

""" 
function utm(latlon)

    ### Identify the UTM zone (each zone is 6° width)

    lat=latlon[:,1]
    lon=latlon[:,2]

    mlon=mean(lon)      # mean value of longitudes
    nz=div(mlon,6)      # integer division
    if mlon>0
        lon0=6*nz+3     # value of central longitude in East UTM zone
    else
        lon0=6*nz-3     # value of central longitude in West UTM zone
    end

    ### Identify the hemisphere

    mlat0=mean(lat)     # mean value of latitudes
    if mlat0>0          # in North hemisphere...
        y0=0            # ... value of equator Northing is 0 (in meters)
    else                # in South hemisphere...
        y0=10e6         # ... value of equator Northing is 10e6 (in meters)
    end

    ### Set other reference values

    lat0=0              # value of the reference latitude (in degrees)
    x0=500e3            # value of Easting at center of UTM zone (in meters)
    r=6371000           # WGS-84 spherical radius of Earth (in meters)
    k=0.9996            # scaling factor for the UTM (adimensional)

    ### Convert degrees to radians

    lon=lon*2*pi/360
    lat=lat*2*pi/360

    lon0=lon0*2*pi/360
    lat0=lat0*2*pi/360

    ### Calculate planar coordinates (Snyder, 1987)

    B=cos.(lat).*sin.(lon .- lon0)
    
    x=atanh.(B)                 
    y=atan.(tan.(lat)./cos.(lon .- lon0)) .- lat0  

    ### Adjust for Earth radius, scaling, and (x0,y0)

    x=k*r*x .+ x0     
    y=k*r*y .+ y0
    c=[x y]

    return c
end