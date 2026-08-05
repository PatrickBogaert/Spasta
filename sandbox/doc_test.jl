function doc_test()

c=rand(5,2)

# 1. single univariate spatial model

modname=["expoV"]
modpar=[[1.5,2]]
K=coord2K(c,c,modname,modpar)
display(K)

modname="expoV"
modpar=[1.5,2]
K=coord2K(c,c,modname,modpar)
display(K)

# 2. nested univariate spatial model

modname=["nugV","expoV"]
modpar=[0.5,[1.5,2]]
K=coord2K(c,c,modname,modpar)
display(K)

# 3. nested multivariate spatial model

modname=["nugV","expoV"]
modpar=[1,[1,2]]
A=[[0.5 0; 0 0.5],[1.5 0;0 1.5]]
K=coord2K(c,c,modname,modpar)
display(K)

# 4. single univariate space-time model

modname="expoC/nugC"
modpar=[1.2,2]
K=coord2K(c,c,modname,modpar;st=true)
display(K)

modname="expoC/gaussC"
modpar=[1.2,2,3]
K=coord2K(c,c,modname,modpar;st=true)
display(K)

modname="expoC/"
modpar=[1.2,2]
K=coord2K(c,c,modname,modpar;st=true)
display(K)

modname="/gaussC"
modpar=[1.2,2,3]
K=coord2K(c,c,modname,modpar;st=true)
display(K)

# 5. single multivariate space-time model

modname="expoC/nugC"
modpar=[1,2]
A=[1.2 0; 0 1.2]
K=coord2K(c,c,modname,modpar;st=true)
display(K)

modname=["expoC/nugC"]
modpar=[[1,2]]
A=[[1.2 0; 0 1.2]]
K=coord2K(c,c,modname,modpar;st=true)
display(K)

# 6. nested univariate space-time model

modname=["expoC/nugC","expoC/gaussC"]
modpar=[[1.2,2],[1.2,2,3]]
K=coord2K(c,c,modname,modpar;st=true)
display(K)

modname=["nugCST","expoC/","/spherC"]
vnug=vexpo=rexpo=vspher=rspher=1
modpar=[vnug,[vexpo,rexpo],[vspher,rspher]]
K=coord2K(c,c,modname,modpar;st=true)
display(K)

# 7. nested multivariate space-time model

modname=["expoC/nugC","expoC/gaussC"]
modpar=[[1,2],[1,2,3]]
A=[[1.2 0; 0 1.2],[1.2 0;0 1.2]]
K=coord2K(c,c,modname,modpar;st=true)
display(K)

    return nothing
end