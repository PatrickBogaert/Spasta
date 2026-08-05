function bubbletest()

    h1=plot(rand(10))
    display(h1)
    
    h2=plot(rand(5))
    plot!(h2;axis=([],false),legend=false)

    h=plot(h1,h2,
           layout=grid(1,2,widths=(6/7,1/7)),
           size=(700,400));  
    display(h)

    return nothing
end