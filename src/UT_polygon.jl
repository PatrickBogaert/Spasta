# Sanitize : UT_polygon - unit testing for polygon

"""
    (x,y,n)=UT_polygon(funcname,x,y)

Unit tests (UT) for sanitazing the format and the consistency of vectors 
that define a polygon using its vertices. Duplicated vertices and aligned
edges are removed. Adequately formatted vectors are returned.

This function is designed to be included in any function that uses 
a polygon defined by its vertices. It handles all relevant tests, 
warning and error messages when needed by referring to the name of 
the caller function.

### Arguments and returns

* funcname : string -- name of the caller function
* x : vector (n) -- coordinates of the polygon vertices along the x axis
* y : vector (n) -- coordinates of the polygon vertices along the y axis
* n : scalar -- number of polygon vertices after sanitization

### Dates & authors

* Modified August 31, 2026 -- Created August 31, 2026
* Patrick Bogaert

"""
function UT_polygon(funcname,x,y)

    ### Check inputs

    if !(isa(x,Vector)) || !(isa(y,Vector))
        @error("$funcname : polygon vertices must be given as vectors.")
    end
    
    if length(x)!==length(y)
        @error("$funcname : vectors for polygon vertices must have same lengths.")   
    end

    ### Remove successive vertices with same coordinates

    n=length(x);
    idx=collect(1:n)
    coll=[collect(1:n);1]                   # account for the last-first vertices
    for i in 1:n                            # loop over the vertices
        ca=[x[coll[i]] y[coll[i]]]              # extract ith vertex in collection
        cb=[x[coll[i+1]] y[coll[i+1]]]          # extract (i+1)th vertex in collection
        d=coord2dist(ca,cb)                     # distance between two vertices
        if iszero(d)                            # if same vertex
            idx=idx[idx.!==coll[i]]                 # tag ith vertex for deletion
        end
    end
                       
    x=x[idx]    # keep only non-duplicated vertices
    y=y[idx]

    ### Remove successive edges aligned on same line

    n=length(x)
    idx=collect(1:n)
    coll=[collect(1:n);[1;2]]               # account for the last-first edges
    for i in 2:n+1                          # loop over the edges                    
        ea=[x[coll[i]]-x[coll[i-1]],
            y[coll[i]]-y[coll[i-1]]]            # extract vector for ith edge in collection
        eb=[x[coll[i+1]]-x[coll[i]],
            y[coll[i+1]]-y[coll[i]]]            # extract vector for (i+1)th edge in collection
        anglea=atan(ea[2],ea[1])                # calcul angle for ith edge 
        angleb=atan(eb[2],eb[1])                # calcul angle for (i+1)th edge 
        if anglea==angleb                       # if edges are aligned
            idx=idx[idx.!==coll[i]]                 # tag (i+1)th vertex for deletion
        end
    end

    x=x[idx]        # keep only non-aligned edges
    y=y[idx]

    ### Check for polygon size after sanitization

    n=length(x)     
    if n<3
        @error("$funcname : a sanitized polygon must at least have 3 vertices.")
    end

    ### Return result

    return x,y,n
end