# Geometry : gridpolygon - create a 2D regular grid inside a polygon

""" 
    c=gridpolygon(x,y,dx,dy)

Generate an array of coordinates that are a subset of a regular grid
whose coordinates are inside a polygon.

### Arguments and returns

* x : vector (n) -- coordinates of the polygon vertices along the x axis
* y : vector (n) -- coordinates of the polygon vertices along the y axis
* dx  : scalar -- spacing of the grid along the x axis
* dy  : scalar -- spacing of the grid along the y axis
* c  : array (nc,2) -- coordinates of the regular grid in the polygon 

### Examples

* Generate coordinates on a regular grid in a non-convex polygon:
```julia-repl
julia> x=[0.1,0.9,0.7,0.9,0.1,0.5]; y=[0.9,0.9,0.4,0.1,0.1,0.6];
       dx=dy=0.05; c=gridpolygon(x,y,dx,dy);
       using Plots; h=plot();
       scatter!(h,c[:,1],c[:,2]; legend=false);
       h=polygonplot(x,y,h); display(h);
```

* If a specific rectangular grid is needed, use instead the `grid2D()` 
  and `ispip()` functions together :
```julia-repl
julia> x=[0.1,0.9,0.7,0.9,0.1,0.5]; y=[0.9,0.9,0.4,0.1,0.1,0.6];
       xgrid=ygrid=0:0.05:1; (c,X,Y)=grid2D(xgrid,ygrid);
       bitvec=ispip(c,x,y); c=c[bitvec,:]
       using Plots; h=plot();
       scatter!(h,c[:,1],c[:,2]; legend=false);
       h=polygonplot(x,y,h); display(h);
```

### Dates & authors

* Modified August 31, 2026 -- Created August 30, 2026
* Patrick Bogaert

""" 
function gridpolygon(x,y,dx,dy)

    ### Do unit test 

    (x,y,_)=UT_polygon("gridpolygon",x,y)

    ### Set parameters for the grid

    lbx=min(x...); ubx=max(x...)        # minimum and maximum along x axis
    lby=min(y...); uby=max(y...)        # ....                along y axis
    rx=ubx-lbx; ry=uby-lby              # ranges along both axes
    nx=floor(rx/dx); ny=floor(ry/dy);   # number of intervals along both axes
    margx=rx-nx*dx                      # total of left and right margin for x axis
    margy=ry-ny*dx                      # ...                            for y axis

    ### Build classical rectangular grid

    xgrid=lbx+margx/2:dx:ubx+margx/2+dx/2     # vector for rectangular along x axis
    ygrid=lby+margy/2:dy:uby+margy/2+dx/2     # ...                    along y axis
    (c,X,Y)=grid2D(xgrid,ygrid)               # coordinates for the rectangular grid2D

    ### Extract subset of coordinates in polygon

    bitvec=ispip(c,x,y);                # check if coordinates are in polygon
    c=c[bitvec,:]                       # keep only those inside the polygon

    return c
end