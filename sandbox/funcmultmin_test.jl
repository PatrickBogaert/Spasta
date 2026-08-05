function funcmultmin_test()

dvao=[
0.0331473  0.109997   81.0
0.078202   0.231168  232.0
0.127234   0.336655  336.0
0.175488   0.481803  506.0
0.225171   0.569067  588.0
0.276259   0.581412  573.0
0.325354   0.742697  708.0
0.375119   0.787361  692.0
0.423825   0.82384   762.0
0.474805   0.939546  815.0
0.5238     1.0369    797.0
0.574205   1.09958   775.0
]

    d=dvao[:,1]
    va=dvao[:,2]
    o=dvao[:,3]
    h=plot(d,va)
    modname="expoV"
    modpari=[1,1]
    (modpar0,hnew)=modelfit(d,va,o,modname,modpari;h)
    display(modpar0)

    param1=collect(0.5:0.01:2)
    param2=collect(0.5:0.02:2)
    (param12,_,_)=grid2D(param1,param2)
    nparam1=length(param1)
    nparam2=length(param2)
    nparam12=size(param12,1)

    w=o./d          # compute weights
    w=w/sum(w)      # normalize weights so they sum to 1
    parvec=true     # use flattened vector of parameters in the model function

    function f(x,w,d,modname,vaco;parvec)
        out=sum((w.*(model(d,modname,x;parvec)-vaco)).^2)  # quadratic loss function
        return out
    end

    sq=[]
    for i in 1:nparam12
        sqi=f(param12[i,:],w,d,modname,va;parvec)
        push!(sq,sqi)
    end

    h=heatmap(param1,param2,reshape(sq,nparam2,nparam1))
    display(h)

    return nothing
end