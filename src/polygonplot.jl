# Plots : polygonplot - overlay a polygon on a plot with masking options

"""
    hnew=polygonplot(x,y,h;kwargsplot...)

Overlay a polygon on an existing plot with optional properties for masking 
the inner side, the outer side and the edges of the polygon. 

### Arguments and returns

* x : vector (n) -- coordinates of the polygon vertices along the x axis
* y : vector (n) -- coordinates of the polygon vertices along the y axis
* h : object -- handle to a previous plot
* hnew : object -- handle to the new plot for subsequent use

### Optional arguments

* kwargsplot : named tuple -- optional keywords attributes for the plots (default value is [])

Useable keywords for kwargsplot are any arbitrary combination of the following ones:

* colorin : color for the polygon inner side (default value is :white)
* colorout : color for the polygon outer side (default value is :white)
* alphain : alpha value for the polygon inner side (default value is 0
* alphaout : alpha value for the polygon outer side (default value is 0)
* linecolor : color of the polygon edges (default value is :black)
* linewidth : width of the polygon edges (default value is 1)
* linestyle : style of the polygon edges (default value is :solid)

This function uses the default GR backend for the Plots package. See the 
corresponding documentation for the possible values of color, alpha, 
linecolor, linewidth and linestyle.

### Examples

* Let us first define a triangle and some random points over the unit square:
```julia-repl
julia> x=[0.8,0.5,0.2,0.8]; y=[0.8,0.2,0.7,0.8];
       n=200; rx=rand(n,1); ry=rand(n,1);
```

* Masking points outside the triangle is obtained with:
```julia-repl
julia> h=scatter(rx,ry;label=false); 
       using Plots; h=polygonplot(x,y,h;alphaout=1); display(h);
```

* Masking points inside the triangle is obtained with:
```julia-repl
julia> h=scatter(rx,ry;label=false); 
       h=polygonplot(x,y,h;alphain=1); display(h);
```

* For overlaying the triangle in red with a transparency:
```julia-repl
julia> h=scatter(rx,ry;label=false); 
       h=polygonplot(x,y,h;alphain=0.4,colorin=:red); display(h);
```

### Dates & authors

* Modified August 24, 2026 -- Created August 22, 2026
* Patrick Bogaert

"""
function polygonplot(x,y,h;kwargsplot...)

     ### Chek for issues with inputs

    if !(isa(x,Vector)) || !(isa(y,Vector))
        @error("polygonplot: both x and y must be vectors.")
    end

    if length(x)!==length(y)
        @error("polygonplot: vectors x and y must have same length.")
    end

    ### set default plot arguments (user-modifiable)

    kwargsdefaultedge=Dict(:linecolor=>:black,:linewidth=>1,:linestyle=>:solid)
    kwargsdefaultin=Dict(:linecolor=>:white,:linewidth=>0,:color=>:white,:alpha=>0)    
    kwargsdefaultout=Dict(:linecolor=>:white,:linewidth=>0,:color=>:white,:alpha=>0)     
    
    ### assign plot arguments

    if isempty(kwargsplot)          # set default values and add nothing else
        kwargsin=kwargsdefaultin
        kwargsout=kwargsdefaultout         
    else                            # add content of kwargsplots at right places
        n=length(kwargsplot)   
        kwargsplot=[kwargsplot...]
        setline=Set([:linecolor,:linewidth,:linestyle])
        for i in 1:n    # overwrite default values for line
            if kwargsplot[i][1] in setline push!(kwargsdefaultline,kwargsplot[i][1]=>kwargsplot[i][2]) end
            if kwargsplot[i][1]==:colorin push!(kwargsdefaultin,:color=>kwargsplot[i][2]) end
            if kwargsplot[i][1]==:alphain push!(kwargsdefaultin,:alpha=>kwargsplot[i][2]) end
            if kwargsplot[i][1]==:colorout push!(kwargsdefaultout,:color=>kwargsplot[i][2]) end
            if kwargsplot[i][1]==:alphaout push!(kwargsdefaultout,:alpha=>kwargsplot[i][2]) end
        end
    end

    kwargsedge=kwargsdefaultedge    # set final values for edeges
    kwargsin=kwargsdefaultin        # set final values for inner
    kwargsout=kwargsdefaultout      # set final values for outer

    ### Get index of lowest x coordinate in (x,y) polygon

    idxmin=sortperm(x)[1]

    ### Rebuild polygon starting from lowest x

    n=length(x)
    idx=collect(1:n)
    
    idxin=idxmin
    if idxmin<n
        idxin=[idxin;idx[idxmin+1:end]]
    end
     if idxmin>1
        idxin=[idxin;idx[1:idxmin-1]]
     end

    ### Get axes limits and define square polygon (starts from upper left )

    hnew=deepcopy(h)            # get copy of input figure

    xrange=xlims(hnew)
    yrange=ylims(hnew)
    xbox=[xrange[1],xrange[1],xrange[2],xrange[2],xrange[1]]
    ybox=[yrange[2],yrange[1],yrange[1],yrange[2],yrange[2]]

    xout=[x[idxin[1]];xbox;x[idxin]]
    yout=[y[idxin[1]];ybox;y[idxin]]

    ### Change backend to GR

    backend_init = backend()    # store current backend for Plots
    backend(:gr)                # switch to GR backend for Plots

    ### Draw inner and outer shapes along with the polygon
 
    plot!(hnew,Shape(xout,yout);label=false,kwargsout...)       # draw outer shape
    plot!(hnew,Shape(x,y);label=false,kwargsin...)              # draw inner shape
    plot!(hnew,x,y;label=false,kwargsedge...)                   # draw polygon
    plot!(hnew;xlims=xrange,ylims=yrange,tick_direction=:out)   # get axes back and set ticks out

    ### Change backend to initial one

    backend(backend_init)

    ### Returns

    return hnew
end