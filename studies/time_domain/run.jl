include(joinpath(@__DIR__,"../../src/study.jl"))
function main()
    selection=["A","B","C"];output=joinpath(@__DIR__,"outputs");horizon=nothing;strict=false;i=1
    while i<=length(ARGS)
        a=ARGS[i]
        if a=="--strict";strict=true
        elseif a=="--case";i+=1;selection=split(ARGS[i],',')
        elseif a=="--output";i+=1;output=abspath(ARGS[i])
        elseif a=="--horizon";i+=1;horizon=parse(Float64,ARGS[i]);horizon>0 || error("Horizon must be positive")
        else;error("Unknown argument $a; use --case A,B,C, --strict, --horizon, --output")
        end
        i+=1
    end
    rows=readcases();issubset(Set(selection),Set(r["case"] for r in rows)) || error("Unknown case")
    for row in rows;row["case"] in selection && run_case(row;strict,horizon,output);end
end
if abspath(PROGRAM_FILE)==@__FILE__;main();end
