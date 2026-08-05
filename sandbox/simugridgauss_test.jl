function simugridgauss_test()

    nsim=1;
    nx=40;
    ny=80;
    x=collect(1:1:nx);
    y=collect(1:1:ny);
    modpar=[1,20];
    (X,Y,Z)=simugridgaussC(x,y,modpar;nsim);
    p1=plot();
    for i in 1:nsim
        p1=surface(x,y,Z[:,:,i],xlabel="x",ylabel="y",camera=(50,50));
        display(p1);
    end

    return nothing
end