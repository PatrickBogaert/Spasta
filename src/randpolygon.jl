# Simulation : randpolygon - draw uniformly distributed locations inside a polygon

"""
    r=randpolygon(n,x,y;algo="pseudo")

Draw 2D random locations that are uniformly distributed inside a polygon. 
The polygon must be simple (i.e., not self-intersecting) and without holes. 

For quasi-random numbers, a rejection method is used. For pseudo-random 
numbers, draws are done on the triangles that are composing the polygon. 
The polygon triangulation is done using a ear clipping algorithm [1,2] 
that runs in O(n^2) time, where n is the number of vertices.

### Arguments and returns

* n : (scalar) -- number of random locations to be drawn
* x : vector (n) -- coordinates of the polygon vertices along the x axis
* y : vector (n) -- coordinates of the polygon vertices along the y axis
* r : array (n by 2) -- coordinates of the random locations

### Optional arguments

* algo : string -- algorithm used for the random draws (default value is "pseudo")
  * algo="pseudo" : use classical pseudo-random numbers
  * algo="quasi" : use Sobol quasi-random numbers

### Examples

* Draw pseudo-random numbers over an irregular pentagon:
```julia-repl
julia> x=[0.7,1,0.7,0.4,0.2]; y=[0,0.5,1,0.8,0.3];
       n=1000; r=randpolygon(n,x,y);
       using Plots; h=scatter(r[:,1],r[:,2];label=false); 
       h=polygonplot(x,y,h); display(h);
```

* Do the same using quasi-random numbers:
```julia-repl
julia> x=[0.7,1,0.7,0.4,0.2]; y=[0,0.5,1,0.8,0.3];
       n=1000; r=randpolygon(n,x,y;algo="quasi");
       using Plots; h=scatter(r[:,1],r[:,2];label=false); 
       h=polygonplot(x,y,h); display(h);
```

### References

* [1] Meisters, G.H. Polygons have ears. The American Mathematical Monthly, Vol. 82, No. 6, pp. 648–651, 1975.
* [2] de Berg, M., Cheong, O., van Kreveld, M., and Overmars, M. Computational Geometry: 
  Algorithms and Applications (3rd ed.). Springer, chap. 3, pp. 45–60, 2008. 

### Dates & authors

* Modified August 31, 2026 -- Created August 26, 2026
* Patrick Bogaert

"""
function randpolygon(n,x,y;algo="pseudo")

    ### Do unit tests

    (x,y,npol)=UT_polygon("randpolygon",x,y)

    ###------ Case 1 : quasi-random numbers with rejection method

    if algo=="quasi"

        lb=[min(x...),min(y...)]        # get lower bounds for hypercube that encloses polygon
        ub=[max(x...),max(y...)]        # get upper bounds ...
        s=SobolSeq(2,lb,ub)             # initialize Sobol sequence with bounds
        r=Array{Float64,}(undef,n,2)    
        count=1
        while count<=n
            ri=next!(s)             # draw random coordinates
            ri=reshape(ri,1,2)      # reshape it as a single line matrix
            bitvec=ispip(ri,x,y)    # check if coordinates are inside polygon
            if bitvec[1]==true      # if true
                r[count,:]=ri           # keep the coordinates
                count=count+1
            end
        end

        return r
    end

    ###------ Case 2 : pseudo-random numbers with polygon triangulation

    ### If polygon is a triangle

    if npol==3
        r=_randtri(n,[x y])     # draw random locations over the triangle
        return r
    end

    ### Do polygon triangulation for pseudo-random numbers

    (X,Y)=_polygon2tri([x y])   # split polygon in triangles

    ### Calculate area of triangles

    s=[]
    ntri=size(X,2)      # get number of triangles
    for i in 1:ntri     # loop over the triangles
        Ti=[X[:,i]';Y[:,i]';[1 1 1]]    # matrix for ith triangle vertices
        si=0.5*abs(det(Ti))             # area of the ith triangle
        push!(s,si)                     # store result in s
    end

    ### Build index for random selection of triangles based on area
    
    idx=[]
    s=[0;cumsum(s)] # cumulative triangle areas
    s=s/s[end]      # equivalent discrete cdf
    for i in 1:n
        idxi=findfirst(rand(1).<s)-1    # find right triangle from random draw
        idxi=clamp(idxi,1,ntri)         # make sure idxi is in [1,ntri]
        push!(idx,idxi)                 # store the result in s
    end

    ### Draw randomly over the various triangles

    r=Array{Float64}(undef,n,2)    # initialize r
    count=1                         # initialize counter

    for i in 1:ntri                 # loop over the triangles
        ni=sum(idx.==i)                 # number of draws in ith triangle
        vi=[X[:,i] Y[:,i]]              # vertices of the ith triangle
        ri=_randtri(ni,vi)              # random locations in ith triangles
        r[count:count+ni-1,:]=ri        # store result
        count=count+ni                  # update counter
    end
    
    ### Return drawn locations over the polygon

    return r
end


#------------------ Function for doing polygon triangulation

"""
    (X,Y)=_polygon2tri(v)

Function used by the `randpolygon()` function only.

Do the polygonal triangulation of a polygon defined by its vertices v. 
The polygon cannot be self-intesecting or have holes.

v : array (m by 2) -- vertices of the polygon (with m>=3)
X : array (3 by n) -- x coordinates of the vertices for the n triangles
Y : array (3 by n) -- y coordinates of the vertices for the n triangles

"""
function _polygon2tri(v)

    ### Copy input arguments

    poly=copy(v)
    triangles_X = Matrix{Float64}(undef, 3, 0)
    triangles_Y = Matrix{Float64}(undef, 3, 0)

    ###------------- Function to check if point is inside triangle

    function is_point_in_triangle(a,b,c,p)
        function cross_product(o,a,b)
            return (a[1]-o[1])*(b[2]-o[2]) - (a[2]-o[2])*(b[1]-o[1])
        end

        d1=cross_product(p,a,b)
        d2=cross_product(p,b,c)
        d3=cross_product(p,c,a)

        has_neg= (d1<0) || (d2<0) || (d3<0)
        has_pos= (d1>0) || (d2>0) || (d3>0)

        return !(has_neg && has_pos)
    end

    ###------------- Function to check if a segment intersect a polygon edge
    
    function does_intersect(a,b,poly)
        n=size(poly,1)
        for i in 1:n
            c=poly[i,:]
            d=poly[i % n+1,:]
            if (a==c || a==d || b==c || b==d)
                continue
            end

            # Calcul des orientations
            o1= (b[1]-a[1]) * (c[2]-a[2]) - (b[2]-a[2]) * (c[1]-a[1])
            o2= (b[1]-a[1]) * (d[2]-a[2]) - (b[2]-a[2]) * (d[1]-a[1])
            o3= (d[1]-c[1]) * (a[2]-c[2]) - (d[2]-c[2]) * (a[1]-c[1])
            o4= (d[1]-c[1]) * (b[2]-c[2]) - (d[2]-c[2]) * (b[1]-c[1])

            if ((o1*o2<0) && (o3*o4<0))
                return true
            end
        end
        return false
    end

    ### Main loop

    while size(poly,1)>3
        n=size(poly,1)
        ear_found=false

        for i in 1:n
            prev=poly[(i-2+n) % n+1,:]
            curr=poly[i,:]
            next=poly[i % n+1,:]

            # check if current vertex is a ear

            is_ear=true
            for j in 1:n
                if j==i || j==(i-2+n) % n+1 || j==i % n+1
                    continue
                end
                if is_point_in_triangle(prev,curr,next,poly[j,:])
                    is_ear=false
                    break
                end
            end

            if is_ear && !does_intersect(prev,next,poly)

                # add triangle to the results
                
                triangle_X=[prev[1] curr[1] next[1]]
                triangle_Y=[prev[2] curr[2] next[2]]
                triangles_X=hcat(triangles_X,triangle_X')
                triangles_Y=hcat(triangles_Y,triangle_Y')

                # delet current polygon vertex

                poly=poly[vcat(1:i-1,i+1:n),:]
                ear_found=true
                break
            end
        end

        if !ear_found
            @error("randpolygon [polygon2tri] : cannot find a ear (polygon could be self-intersecting or is not simple).")
        end
    end

    ### Add the last triangle

    if size(poly,1)==3
        triangle_X=poly[:,1]'
        triangle_Y=poly[:,2]'
        triangles_X=hcat(triangles_X,triangle_X')
        triangles_Y=hcat(triangles_Y,triangle_Y')
    end

    return triangles_X,triangles_Y
end


#------------------ Function for randomly drawing inside a triangle

"""
    r=_randtri(n,v)

Function used by the `randpolygon()` function only.

Draw 2D random locations that are uniformly distributed over 
the inner area of an arbitrary triangle.

n : scalar (integer) -- number of random locations to be drawn
v : array (3 by 2) -- coordinates of the triangle vertices
r : array (n by 2) -- coordinates of the random locations

"""
function _randtri(n,v)

    ### Generate random values over the unit square

    u=rand(n,2)
    isbelow=(u[:,2].<u[:,1])        # identify locations below bisector

    ### Convert to random uniform over the right triangle below bisector

    utemp=u[.!isbelow,:];           # select locations above bisector
    utemp=[utemp[:,2] utemp[:,1]]   # invert x and y coordinates
    u=[u[isbelow,:];utemp]          # get all locations over right triangle

    ### Define affine transform towards triangle v (last line is always [1 1 1])

    A=[[0 1 1];[0 0 1];[1 1 1] ]    # vertices of initial right triangle
    B=[v';[1 1 1]]                  # vertices of destination triangle v
    M=B*(A\I)                       # solution of affine transform B=M*A

    ### Convert u to vertices of corresponding triangles

    a=[u ones(n,1)]                 # augment u with a column of 1's
    a=a'                            # vertices of "triangles" for u 

    ### Do affine transform and get coordinates

    b=M*a                           # vertices of triangles after affine transform
    r=b[1:2,:]                      # extract coordinates of r (two first lines of b)
    r=convert(Array,r');            # convert coordinates to n by 2 array

    return r
end

