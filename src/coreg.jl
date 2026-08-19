# Covariography : coreg - joint estimation of (cross-)(co)variograms

""" 
    (D,VaCo,O)=coreg(c,z,idx,cl;output="va",disp=false)

Estimate jointly the (cross-)(co)variograms using a set of samples from
spatial random variables. For doing separate estimations for each 
(pair of) variable(s), see the various `(cross)(co)variogram()` functions.

If needed, see the `noidx2idx()` function for converting pairs of (ci,zi) 
coordinates and values for distinct variables to single array of coordinates, 
vector of values and index.

### Arguments and returns

* c : array (n,ndim) -- coordinates at n locations 
* z : vector (n) -- sample values for nv variables at these locations
* idx : vector (n) -- positive integer values in {1,...,nv} for indexing variables in z
* cl : vector (nc+1) -- bounds of the distance intervals
* D : array (nv,nv) -- tuples (nc) of mean distance in the nc intervals, so that
      D[i,j] are the mean distances for the VaCo[i,j] estimate
* VaCo : array (nv,nv) -- tuples (nc) of estimated (cross-)(co)variogram values,
         where VaCo[i,i] is the (co)variogram estimate for the ith variable, while
         VaCo[i,j] is the cross-(co)variogram estimate between variables i and j
* O : array (nv,nv) -- tuples (nc) of number of pairs in the nc intervals, so that
      O[i,j] are the number of pairs for the VaCo[i,j] estimate
* h : object -- handle to the plot for subsequent use (only if disp=true)

Distance interval are open on the left and closed on the right, 
i.e. with (cl[i],cl[i+1]] for the ith interval.

### Optional arguments

* output : string -- "va" or "co" for estimating (cross-)variograms or 
  (cross-)covariograms, respectively (default value is "va")
* disp : boolean -- true for drawing the estimated (cross-)(co)variograms (default value is false)

When locations are not the same for all variables, the cross-variograms between
distinct variables i and j can only be estimated using the (possibly empty) set 
of collocated values for these variables. Use output="co" for avoiding this 
limitation by computing cross-covariograms instead.

The sample (co)variance estimates are represented as horizontal dashed lines
on the figure for the (cross-)variograms. The sample (co)variance estimates 
(when estimable from collocated values) are represented as markers at a null 
distance on the figure for the (cross-)covariograms.

### Examples

* See the various `(cross)(co)variogram()` functions for a detailed description of 
  the various arguments and for the various results found in D[i,j],VaCo[i,j] and
  O[i,j]. Note that d=[D[i,j]...], va/co=[VaCo[i,j]...] and o=[O[i,j]...] are
  the return that would have been obtained by calling separately the corresponding 
  `(cross)variogram()`/`(cross)covariogram()` functions.

### Dates & authors

* Modified June 16, 2026 -- Created March 17, 2026
* Patrick Bogaert

"""
function coreg(c,z,idx,cl;output="va",disp=false)

    ### Check for input issues

    if output!=="va" && output!=="co"
        @error("coreg : output argument must be \"va\" or \"co\".")
        return
    end

    ### Get dimensions

    nv=unique(idx)          # list of present variables
    nvtot=length(nv)        # number of distinct variables

    ### Loop over the variables that are present (i.e., nvtot<=nvmax)

    D=Array{Tuple}(undef,nvtot,nvtot)
    VaCo=Array{Tuple}(undef,nvtot,nvtot)
    O=Array{Tuple}(undef,nvtot,nvtot)

    if output=="va"     #--- if (cross-)variograms are requested
        for i in 1:nvtot 
            for j in i:nvtot
                if i==j 
                    ci=c[idx.==nv[i],:]
                    zi=z[idx.==nv[i]]
                    (d,va,o)=variogram(ci,zi,cl)
                    D[i,i]=Tuple(d)
                    VaCo[i,i]=Tuple(va)
                    O[i,i]=Tuple(o)
                else
                    ci=c[idx.==nv[i],:]
                    cj=c[idx.==nv[j],:]
                    zi=z[idx.==nv[i]]
                    zj=z[idx.==nv[j]]
                    (idx1,idx2)=duplicate(ci,cj)
                    (d,va,o)=crossvariogram(ci[idx1,:],zi[idx1],zj[idx2],cl)
                    D[i,j]=Tuple(d); D[j,i]=Tuple(d)
                    VaCo[i,j]=Tuple(va); VaCo[j,i]=Tuple(va)
                    O[i,j]=Tuple(o); O[j,i]=Tuple(o)
                end
            end
        end
    end

    if output=="co"                #--- if (cross-)covariograms are requested
        for i in 1:nvtot
            for j in i:nvtot
                if i==j 
                    ci=c[idx.==nv[i],:]
                    zi=z[idx.==nv[i]]
                    (d,co,o)=covariogram(ci,zi,cl)
                    D[i,i]=Tuple(d)
                    VaCo[i,i]=Tuple(co)
                    O[i,i]=Tuple(o)
                else
                    ci=c[idx.==nv[i],:]
                    cj=c[idx.==nv[j],:]
                    zi=z[idx.==nv[i]]
                    zj=z[idx.==nv[j]]
                    (d,co,o)=crosscovariogram(ci,cj,zi,zj,cl)
                    D[i,j]=Tuple(d); D[j,i]=Tuple(d)
                    VaCo[i,j]=Tuple(co); VaCo[j,i]=Tuple(co)
                    O[i,j]=Tuple(o); O[j,i]=Tuple(o)

                end
            end
        end
    end

    ### Display figure if needed

    if disp==true
        h=_coregplot(c,z,idx,cl,D,VaCo,output)
        return D,VaCo,O,h
    else
        return D,VaCo,O
    end

end

#------------------ Function for plotting the estimated (cross-)(co)variogram models
"""
    _coregplot(...)

Undocumented function used by the `coreg()` function only.

"""
function _coregplot(c,z,idx,cl,D,VaCo,output)

    nv=unique(idx)          # list of present variables
    nvtot=length(nv)        # number of distinct variables

    backend_init = backend()    # store current backend for Plots
    backend(:gr)                # switch to GR backend for Plots

    h=plot(layout=(nvtot,nvtot))    # open blank figure
    (width,height)=h[:size]         # get size values
    k=0.75                          # scaling factor
    plot!(h,size=(k*nvtot*width,k*nvtot*height))  # multiply size by number of variables

    #--- Case for (cross-)variogram outputs

    if  output=="va"   

        count=0
        for i in 1:nvtot
            for j in 1:nvtot
                count=count+1

                #--- display variograms on diagonal subplots

                if i==j  
                    zi=z[idx.==nv[i]]                  
                    varz=var(zi)
                    d=[D[i,i]...]
                    va=[VaCo[i,i]...]

                    plot!(h,subplot=count,
                        d,va,
                        xlimits=(-0.01*max(cl...),1.1*max(cl...)),
                        ylimits=(-0.01*varz,1.1*max(va...,varz)),
                        linecolor=:blue,
                        legend=false,
                        xlabel = "Distance",
                        ylabel = "Variogram $(nv[i])",
                        frame=:origin
                    )
                    scatter!(h,subplot=count,
                        d,va,markercolor=:blue
                    )
                    plot!(h,subplot=count,
                        [0;max(cl...)],[varz;varz],
                        linestyle=:dash,linecolor=:teal
                    )
                    if i==1 
                        plot!(h,subplot=count,left_margin=3mm*nvtot)
                    end
                    if i==nvtot
                        plot!(h,subplot=count,bottom_margin=2mm*nvtot)
                    end
                end

                #--- display cross-variograms on above diagonal subplots

                if i<j
                     #--- select zi,zj values as same locations
                    ci=c[idx.==nv[i],:]
                    cj=c[idx.==nv[j],:]
                    zi=z[idx.==nv[i]]
                    zj=z[idx.==nv[j]]
                    (idx1,idx2)=duplicate(ci,cj)
                    zi=zi[idx1]
                    zj=zj[idx2]
                
                    if length(zi)>2
                        covz1z2=cov(zi,zj)
                    else
                        covz1z2=missing
                    end

                    d=[D[i,i]...]
                    va=[VaCo[i,j]...]

                    plot!(h,subplot=count,
                        d,va,
                        xlimits=(-0.01*max(cl...),1.1*max(cl...)),
                        linecolor=:blue,
                        legend=false,
                        frame=:origin
                    )
                    scatter!(h,subplot=count,
                        d,va,markercolor=:blue
                    )
                    plot!(h,subplot=count,
                        [0;max(cl...)],[covz1z2;covz1z2],
                        linestyle=:dash,
                        linecolor=:teal
                    )
                end

                #--- display nothing on sub-diagonal subplots

                if i>j
                    plot!(h,subplot=count,legend=false,grid=false,foreground_color_subplot=:white)
                end
            end
        end
        display(h)
        backend(backend_init)       # change backend to initial one
    end

    #--- Case for (cross-)covariogram outputs

    if output=="co"   

        count=0
        for i in 1:nvtot
            for j in 1:nvtot
                count=count+1

                #--- display covariograms on diagonal subplots

                if i==j                    
                    zi=z[idx.==nv[i]]                  
                    d=[D[i,i]...]
                    co=[VaCo[i,i]...]

                    plot!(h,subplot=count,
                        d,co,
                        xlimits=(-0.01*max(cl...),1.1*max(cl...)),
                        linecolor=:blue,
                        legend=false,
                        xlabel = "Distance",
                        ylabel = "Covariogram $(nv[i])",
                        frame=:origin
                    )
                    scatter!(h,subplot=count,
                        d[2:end],co[2:end],markercolor=:blue
                    )
                    scatter!(h,subplot=count,
                        [d[1]],[co[1]],markercolor=:red
                    )
                    if i==1 
                        plot!(h,subplot=count,left_margin=3mm*nvtot)
                    end
                    if i==nvtot
                        plot!(h,subplot=count,bottom_margin=2mm*nvtot)
                    end
                end

                #--- display cross-covariograms on above diagonal subplots

                if i<j
                    #--- select zi,zj values as same locations
                    ci=c[idx.==nv[i],:]
                    cj=c[idx.==nv[j],:]
                    zi=z[idx.==nv[i]]
                    zj=z[idx.==nv[j]]
                    (idx1,idx2)=duplicate(ci,cj)
                    zi=zi[idx1]
                    zj=zj[idx2]

                    d=[D[i,i]...]
                    co=[VaCo[i,j]...]

                    plot!(h,subplot=count,
                        d,co,
                        xlimits=(-0.01*max(cl...),1.1*max(cl...)),
                        linecolor=:blue,
                        legend=false,
                        frame=:origin
                    )
                    scatter!(h,subplot=count,
                        d[2:end],co[2:end],markercolor=:blue
                    )
                    scatter!(h,subplot=count,
                        [d[1]],[co[1]],markercolor=:red
                    )
                end

                #--- display nothing on sub-diagonal subplots

                if i>j
                    plot!(h,subplot=count,legend=false,grid=false,foreground_color_subplot=:white)
                end
            end
        end

        display(h)
        backend(backend_init)       # change backend to initial one
    end

    return h
end