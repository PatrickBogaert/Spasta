# Geometry : ispip - point-in-polygon binary test for coordinates

"""
    bitvec=ispip(c,x,y)

Check if 2D locations are points-in-polygon (pip) using the ray casting algorithm
[1], aka the even-odd rule. The polygon must be simple (i.e., not self-intersecting) 
and without holes. Locations lying on the polygon boundary are considered as
in the polygon.
    
### Arguments and returns

* c : array (n,2) -- coordinates in 2D at n locations
* x : vector (nv) -- coordinates of the polygon vertices along the x axis
* y : vector (nv) -- coordinates of the polygon vertices along the y axis
* bitvec : vector (n) -- if bitvec[i]=true, the ith location is inside the polygon

### Examples

* Check if random locations over the unit square are inside a non-convex polygon:
```julia-repl
julia> x=[0.1,0.9,0.7,0.9,0.1,0.5]; y=[0.9,0.9,0.4,0.1,0.1,0.6];
       n=200; c=rand(n,2); bitvec=ispip(c,x,y);
       c_in=c[bitvec,:]; c_out=c[.!bitvec,:];
       using Plots; h=plot();
       scatter!(h,c_in[:,1],c_in[:,2];markercolor=:blue,legend=false);
       scatter!(h,c_out[:,1],c_out[:,2];markercolor=:red,legend=false);
       h=polygonplot(x,y,h); display(h);
```

### References

[1] Shimrat, M. Algorithm 112: Position of point relative to polygon. Communications of 
    the ACM, Vol. 5, No. 8, p. 434, 1962.

### Dates & authors

* Modified August 31, 2026 -- Created August 30, 2026
* Patrick Bogaert

"""
function ispip(c,x,y)

    ### Do unit test and get dimensions
    
    (x,y,_)=UT_polygon("ispip",x,y)
    n=size(c,1)

    ### Main loop

    bitvec=[]
    for i in 1:n 
        bitveci=_raycasting(c[i,1],c[i,2],x,y)    # ray casting algorithm
        push!(bitvec,bitveci)
    end
    bitvec=Bool.(bitvec)    # Force conversion to Boolean

    ### Return result

    return bitvec

end


#------------------ Function for detecting locations on polygon boundary
"""
   _isonboundary(x0,y0,x,y;tol=1e-10)

Undocumented function used by the `ispip()` function only.

"""
function _isonboundary(x0,y0,x,y;tol=1e-10)

    n=length(x)             # get the number of polygon vertices
    coll=[collect(1:n);1]   # account for the last-first vertices

    for i in 1:n            # loop over the polygon edges

        ### Extract ith and (i+1)th edges

        xa,ya=x[coll[i]],y[coll[i]]
        xb,yb=x[coll[i+1]],y[coll[i+1]]

        ### Vectorial product (xb-xa,yb-ya) x (x0-xa,y0-ya)

        cross=(xb-xa)*(y0-ya)-(yb-ya)*(x0-xa)

        ### Local scale so tolerance is not unit-dependent

        scale=max(1.0, abs(xb-xa), abs(yb-ya), abs(x0-xa), abs(y0-ya))

        ### Check for edge on polygon boundary

        iscollinear=abs(cross) <= tol*scale
        isinboxx= (x0 >= min(xa,xb)-tol) && (x0 <= max(xa,xb)+tol)
        isinboxy= (y0 >= min(ya,yb)-tol) && (y0 <= max(ya,yb)+tol)

        if iscollinear && isinboxx && isinboxy
            return true
        end
    end

    return false
end


#------------------ Function for ray casting a single 2D location
"""
   _raycasting(x0,y0,x,y)

Undocumented function used by the `ispip()` function only.

"""
function _raycasting(x0,y0,x,y)

    ### Special case : a point is on the polygon boundary

    if _isonboundary(x0,y0,x,y)
        return true          # by convention, lying on the boundary is lying inside
    end

    ### Get dimensions and initialize

    n=length(x)             # get the number of polygon vertices
    coll=[collect(1:n);1]   # account for the last-first vertices
    isinedge=[]             # initialize Boolean vector : horizontal line is crossing an edge 

    ### Main loop over polygon edges

    for i in 1:n
        ypos=[y[coll[i]],y[coll[i+1]]]      # vertical coordinates of ith edge
        lb=min(ypos...)                     # minimum y coordinate at end of ith edge
        ub=max(ypos...)                     # maximum y coordinate at end of ith edge
        isinedgei=(y0>=lb) && (y0<ub)       # horizontal line crosses ith edge; interval is [lb,ub)
        push!(isinedge,isinedgei)           # store the various results
    end

    isinedge=Bool.(isinedge)     # convert to Boolean vector 

    ### Interpolate x values for tagged edges

    xinterp=[]

    for i in 1:n  
        if isinedge[i]==true                # if horizontal line crosses ith edge

            xpos=[x[coll[i]],x[coll[i+1]]]      # horizontal coordinates of ith edge
            ypos=[y[coll[i]],y[coll[i+1]]]      # vertical coordinates of ith edge

            if ypos[2]<ypos[1]                  # case for non-ascending y values
                xpos=[xpos[2],xpos[1]]              # invert position of values for x
                ypos=[ypos[2],ypos[1]]              # invert position of values for y
            end     

            xinterpi=interp1D(y0,[ypos xpos])   # interpolate coordinate xinterp at y0  
            push!(xinterp,xinterpi)             # store corresponding value

        end
    end

    ### Count the number of crossing from x0 to the right

    isinside=false                  # set false as default value
    if !isempty(xinterp)            # if there is at least one crossing
        count=sum(xinterp.>=x0)         # count the number of crossing right to x0
        if (count/2)!==round(count/2)   # if this number is odd
            isinside=true                   # change value to true
        end
    end

    return isinside
end
