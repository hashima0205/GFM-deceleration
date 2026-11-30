# Shared integration and run-record helpers. Loading this file starts no runs.
include("model.jl")
using .GFMModel, OrdinaryDiffEq, DelimitedFiles, LinearAlgebra, TOML, SHA
using Base.Threads
const ROOT=normpath(joinpath(@__DIR__,".."))
const CASES_FILE=joinpath(ROOT,"studies/time_domain/cases.csv")
const PARAMETERS_FILE=joinpath(ROOT,"models/parameters.toml")
function readcases(file=CASES_FILE)
    lines=readlines(file);headers=split(lines[1],',')
    [Dict(String(k)=>String(v) for (k,v) in zip(headers,split(l,','))) for l in lines[2:end] if !isempty(strip(l))]
end
function writecsv(path,header,rows)
    open(path,"w") do io
        println(io,join(header,','));for row in rows;println(io,join(row,','));end
    end
end
compress(path)=run(`gzip -f $path`)
filehash(path)=bytes2hex(sha256(read(path)))
function code_identity()
    files=sort(filter(p->endswith(p,".jl"),readdir(joinpath(ROOT,"models");join=true)))
    append!(files,[joinpath(ROOT,p) for p in ["studies/time_domain/run.jl","studies/basin/run.jl","JuliaProject.toml","JuliaManifest.toml"]])
    Dict(relpath(p,ROOT)=>filehash(p) for p in files)
end
function input_identity(row;section=nothing)
    files=["models/parameters.toml","models/settings.toml","models/pre_seed.csv","models/post_seed.csv","studies/time_domain/cases.csv"]
    section===nothing || push!(files,section)
    Dict(p=>filehash(joinpath(ROOT,p)) for p in files)
end
function assert_hashes(hashes,label)
    for (path,expected) in hashes
        actual=isfile(joinpath(ROOT,path)) ? filehash(joinpath(ROOT,path)) : "missing"
        actual==expected || error("Stale $label: $path differs from its recorded identity.")
    end
end
function verify_reference(folder)
    path=joinpath(folder,"run_record.toml")
    if isfile(path)
        record=TOML.parsefile(path)
        assert_hashes(record["code"],"run code")
        assert_hashes(record["inputs"],"run inputs")
        assert_hashes(record["files"],"saved data")
        return
    end
    manifest=TOML.parsefile(joinpath(ROOT,"studies/time_domain/data/manifest.toml"))
    # Reference data identify the preserved publication runs; new runs record current code separately.
    prefix=relpath(folder,ROOT)*"/"
    files=Dict(k=>v for (k,v) in manifest["files"] if startswith(k,prefix))
    isempty(files) && error("No saved-data identity for $folder")
    assert_hashes(manifest["model"],"model/input")
    assert_hashes(files,"saved data")
end
function prepare_output(dir,row;kind,section=nothing,resume=false,options=Dict())
    destination=abspath(dir)
    for study in ["time_domain","basin"], protected in ["figures"]
        p=joinpath(ROOT,"studies",study,protected)
        (destination==p || startswith(destination,p*"/")) && error("Reference directory is read-only: $p")
    end
    for p in [joinpath(ROOT,"models"),joinpath(ROOT,"docs")]
        (destination==p || startswith(destination,p*"/")) && error("Source directory is read-only: $p")
    end
    record=Dict("kind"=>kind,"case"=>row,"inputs"=>input_identity(row;section),"code"=>code_identity(),"options"=>options,"config_text"=>read(PARAMETERS_FILE,String),"study_text"=>read(joinpath(ROOT,"models/settings.toml"),String))
    section===nothing || (record["section_text"]=read(joinpath(ROOT,section),String))
    path=joinpath(dir,"run_record.toml")
    if isdir(dir) && !isempty(readdir(dir))
        resume && isfile(path) || error("Output exists: $dir. Choose a new --data directory.")
        previous=TOML.parsefile(path)
        all(get(previous,k,nothing)==v for (k,v) in record) || error("Input/code/options mismatch in $dir")
    else
        mkpath(dir);open(path,"w") do io;TOML.print(io,record);end
    end
end
function finish_output(dir)
    path=joinpath(dir,"run_record.toml");record=TOML.parsefile(path)
    record["files"]=Dict(relpath(joinpath(dir,p),ROOT)=>filehash(joinpath(dir,p)) for p in readdir(dir) if isfile(joinpath(dir,p)) && p!="run_record.toml")
    open(path,"w") do io;TOML.print(io,record);end
end
function result_root()
    i=findfirst(==("--results"),ARGS)
    i===nothing ? joinpath(ROOT,"studies/time_domain/data") : abspath(ARGS[i+1])
end
include("analysis.jl")
include("simulation.jl")
