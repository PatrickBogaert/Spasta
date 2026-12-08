# Plots : pcaplot - plot principal component analysis results

"""
    (Y,ratio,h)=pcaplot(X;minratio=1,reduce=true,colname=missing)

Plot the results of a principal component analysis (PCA) and return the k 
first components.

### Arguments and returns

* X : array (n,p) -- matrix of n observed p-dimensional line vectors (with p<=n)
* Y : array (n,k) -- matrix of n projected k-dimensional line vectors (with k<=p)
* ratio : scalar -- percentage of explained variance using the k components (in [0,1])
* h : object -- handle to the plot for subsequent use

### Optional arguments

* minratio : scalar -- minimum acceptable percentage of explained variance (in [0,1])
* reduce : boolean -- true for reduction after centering (default value is true)
* colname : vector (p) -- strings with names for the columns of X (default value is missing)

If minratio is not specified, all components are kept and Y has same dimensions as X. 
If minratio is specified, then Y is a (n,k) array such that the part of the initial 
variance explained by these k components is at least equal to minratio. In both cases, 
Y is an array of orthogonal components, i.e. Y'*Y is a diagonal matrix (up to the 
rounding errors).

If reduce is false, the PCA is conducted using the covariance matrix, while the
correlation matrix is used when reduce is true.

### Examples

* Let us first randomly simulate X with n=100 and p=5, where C is the covariance matrix:
```julia-repl
julia> n=100; p=5; A=randn(p,p); C=A'*A;  
       L=cholesky(C).L;                   
       X=Array{Float64}(undef,n,p);
       for i in 1:n xi=L*randn(p,1); X[i,:]=xi'; end
```

* Using the function as a simple exploratory analysis tool:
```julia-repl
julia> colname=["a","b","c","d","e"];
       (Y,ratio,h)=pcaplot(X;colname); display(h);
```

* Using it for dimensionality reduction, by preserving at least 80% of the initial variance:
```julia-repl
julia> (Y,ratio,h)=pcaplot(X;minratio=0.8); 
       display(size(Y)); display(ratio);
```

### Dates & authors

* Modified November 23, 2026 -- Created November 20, 2026
* Patrick Bogaert

"""
function pcaplot(X;minratio=1,reduce=true,colname=missing)
      
   ### Check input and get dimensions

   if minratio<0 || minratio>1
      @error("pcaplot: minvar must be in [0,1].")
      return
   end

   (n,p)=size(X)
   if n<p
      @error("pcaplot: dimensions for X must respect p<=n.")
      return
   end

   X=deepcopy(X)

   ### Centering and standardizing

   m=mean(X,dims=1)
   for i in 1:p
      X[:,i]=X[:,i].-m[i]     # centering columnwise
   end

   if reduce==true
      s=std(X,dims=1)
      for i in 1:p
         X[:,i]=X[:,i]./s[i]  # reducing columnwise if needed
      end
   end

   ### Do computations

   C=cov(X)                   # experimental covariance matrix
   (lam,V)=eigen(C)           # eigenvalues and eigenvectors
   idx=sortperm(lam)          # index of sorted eigenvalues
   lam=lam[idx[end:-1:1]]     # sort eigenvalues in decreasing order
   V=V[:,idx[end:-1:1]]       # sort eigenvectors accordingly
   varrel=lam/sum(lam)        # relative variances as normalized eigenvalues
   cumvarrel=cumsum(varrel)   # cumulative relative variance
   k=sum(cumvarrel.<minratio)+1 # number of components to keep for reaching minvar 
   k=min(k,p)                 # make sure that k does not exceed p
   ratio=cumvarrel[k]         # fraction of explained variance by k components
   W=V[:,1:k]                 # keep the last k eigenvectors
   Y=X*W                      # project X in subspace of k orthogonal factors

   if k==1 && disp==true
       @warn("pcaplot : a single principal component was selected; no graphics will be displayed.")
      disp=false
   end
   
   ### Change backend to GR

   backend_init = backend()    # store current backend for Plots
   backend(:gr)         

   ### Subplot 1: cumulative relative variances

   h1=plot();
   if minratio<1  
      plot!(h1,[0.5,p+1],[minratio,minratio]*100,
      linestyle=:dash,
      color=:black
      )
   end
   scatter!(h1,cumvarrel*100)
   plot!(h1;
      xlims=(0.5,p+0.5),ylims=(0,110),
      yticks=(0:10:100),
      xlabel="Number of components",
      ylabel="Explained variance (%)",
      title="Cumulative explained variance",
      legend=false
   )

   ### Subplot2: correlation circle

   corrcircle=Array{Float64}(undef,p,2)
   theta=Vector{Float64}(undef,p)
   for i in 1:p
      for j in 1:2
         corrcircle[i,j]=cor(X[:,i],Y[:,j])
      end
      theta[i]=atan(corrcircle[i,2],corrcircle[i,1])
   end

   h2=plot();
   for i in 1:p
      plot!(h2,[0,corrcircle[i,1]],[0,corrcircle[i,2]];
         color=:black,
         legend=false
      )
   end
   scatter!(h2,corrcircle[:,1],corrcircle[:,2];)

   if ismissing(colname)
      colname=string.(collect(1:p))
   end
   for i in 1:p
      annotate!(h2,corrcircle[i,1]+0.15*cos(theta[i]),corrcircle[i,2]+0.15*sin(theta[i]),
      "$(colname[i])";color=:black
      )
   end
  
   ang=collect(0:0.02*pi:2.02*pi)
   xc=cos.(ang)
   yc=sin.(ang)

   plot!(h2,xc,yc,
      linestyle=:dash,
      color=:black
   )
   plot!(h2;
      xlims=(-1.2,1.2),ylims=(-1.2,1.2),
      xticks=(-1:0.5:1),yticks=(-1:0.5:1),
      aspect_ratio=:equal,
      xlabel="Component 1 ($(round(varrel[1]*100,digits=1)) %) ",
      ylabel="Component 2 ($(round(varrel[2]*100,digits=1)) %) ",
      title="Correlation circle"
   )

   ### Build single figure

   l=@layout [a b]               # layout as 1 by 2 suplots
   h=plot(h1,h2;layout=l)           
   (width,height)=h[:size]       # get plot size 
   k=1.5                         # scaling factor for size
   plot!(h;
      size=(k*width,height),     # multiply width by scaling factor
      margin=5mm
   )

   ### Change backend to initial one

   backend(backend_init)

   ### Returns

   return Y,ratio,h

end
