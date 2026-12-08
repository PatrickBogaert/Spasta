# Utilities : content - get the content of Spasta.jl as a list of functions

"""
    funcinfo=content(;verb=true)

Get the functions included in Spasta.jl as a formatted list organized by theme.

### Arguments and returns

* funcinfo : array (n,3) -- strings related to the n functions, with :
    * funcinfo[:,1] : themes to which the functions are related
    * funcinfo[:,2] : names of the functions (sorted in alphabetical order)
    * funcinfo[:,3] : short descriptions of the functions' goal

### Optional arguments

verb : boolean -- verbose mode; if true, print the formatted list of files

The proper functioning of this function relies on the fact that each function 
is in a distinct *.jl file in the /src folder located at the root of the Spasta 
directory, with the same file name as the function name and with a first line 
in the *.jl file that respects the following syntax :

`# Theme : funcname - short description of funcname's goal on a single line`

### Examples

* For displaying the formatted list of functions (without displaying funcinfo):
```julia-repl 
julia> content();
```

### Dates & authors

* Modified November 26, 2026 -- Created April 08, 2026
* Patrick Bogaert

"""
function content(;verb=true)

    ### Switch to the right folder (content.jl is in the same folder as Spasta.jl module)

    contentdir=@__DIR__     # get the path to the "content.jl" function
    currentdir=pwd()        # store the current path
    cd(contentdir)          # switch to the right folder

    ### Read first line of all files in folder

    filelist=readdir(contentdir)  
    n=length(filelist)
    file1stline=Vector{String}(undef,n)
    for i in 1:n    
        file1stline[i]=readline(filelist[i])
    end

    ### Get themes, function name and goal as 1st line in file

    functhem=Vector{String}(undef,n)
    funcname=Vector{String}(undef,n)
    funcgoal=Vector{String}(undef,n)

    maxlength=0
    for i in 1:n
        str=file1stline[i]                          # get the ith string
        idx_hash=findfirst(isequal('#'), str)       # get position of "#"
        idx_colu=findfirst(isequal(':'), str)       # get position of ":"
        idx_hyph=findfirst(isequal('-'), str)       # get position of "-"

        cond1=(!isnothing(idx_hash))            # hash, colu and hyphen must be present
        cond2=(!isnothing(idx_colu))
        cond3=(!isnothing(idx_hyph))

        if all([cond1,cond2,cond3])
            cond4=((idx_hash+1)<(idx_colu-1))   # they must be ordered as hash,colu,hyphen
            cond5=((idx_colu+1)<(idx_hyph-1))
            cond6=((idx_hyph+1)<length(str))
        else
            cond4=cond5=cond6=false
        end

        if all([cond1,cond2,cond3,cond4,cond5,cond6])
            functhem[i]=strip(str[idx_hash+1:idx_colu-1])
            funcname[i]=strip(str[idx_colu+1:idx_hyph-1])
            funcgoal[i]=strip(str[idx_hyph+1:end])
        else
            functhem[i]="unknown"         # if no expected information on 1st line
            funcname[i]=funcname[i]       # store simply the full name of the file
            funcgoal[i]="unknown"
        end
        maxlength=max(maxlength,length(funcname[i]))   # get the maximum length over all names
    end

    funcinfo=[functhem funcname funcgoal] 
    funcinfo=sortslices(funcinfo,dims=1,by=x->(x[1],x[2]))  # sort by theme then by name

    ### If requested, display the file names by themes

    themes=unique(functhem)     # unique occurence of each theme
    themes=sort(themes)         # sort themes in order

    if verb==true
        println()
        for i in eachindex(themes)
            printstyled(uppercase(themes[i]),color=:blue)
            println()
            idx=findall(isequal.(functhem,themes[i]))
            funcnamei=funcname[idx]
            funcgoali=funcgoal[idx]
            for j in eachindex(idx)
                difflength=maxlength-length(funcnamei[j])
                blk=repeat(" ",difflength)
                print("   "*funcnamei[j]*blk)
                println(" - ",funcgoali[j])
            end
        end
    end

    ### Switch back to the original folder

    cd(currentdir)

    ### Returns

    return funcinfo

end