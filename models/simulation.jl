# Shared numerical entry for time-domain and Basin studies. Loading starts no runs.
include("model.jl")
using .GFMModel, OrdinaryDiffEq, DelimitedFiles, LinearAlgebra, TOML
include("analysis.jl")

function solvepart(y,s,a,b;strict=false,step=.02)
 p=STUDY["solver"]
 ts=sort(unique(vcat(collect(a:step:b),[a,b])))
 solve(ODEProblem(rhs!,copy(y),(a,b),s),Rodas5P();reltol=strict ? p["strict_reltol"] : p["reltol"],
       abstol=strict ? p["strict_abstol"] : p["abstol"],dtmax=strict ? p["strict_dtmax_s"] : p["dtmax_s"],
       saveat=ts,save_everystep=false,dense=false,maxiters=p["maxiters"])
end
