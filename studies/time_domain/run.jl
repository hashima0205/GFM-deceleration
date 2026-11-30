include(joinpath(@__DIR__,"../../models/simulation.jl"))
include(joinpath(@__DIR__,"../io.jl"))
function compute_case(row;strict=false,horizon=nothing,save=true,output=joinpath(ROOT,"studies/time_domain/data"))
 c=load_config(joinpath(ROOT,"models/parameters.toml"),row)
 tag=row["case"];dir=joinpath(output,tag)
 h=horizon===nothing ? parse(Float64,row["horizon"]) : horizon
 prepare_output(dir,row;kind="case",options=Dict("strict"=>strict,"horizon"=>h))
 p=STUDY["solver"]
 seeds=get(STUDY["seeds"],row["case"],STUDY["seeds"]["main"])
 seedfile=joinpath(ROOT,seeds["pre"])
 seed=vec(readdlm(seedfile,',',Float64));pre_s=make_stage(c,"pre");post_s=make_stage(c,"post")
 y0,ep=equilibrium(legacy_to_native(seed,c),pre_s)
 target_seed=vec(readdlm(joinpath(ROOT,seeds["post"]),',',Float64))
 target,eq=equilibrium(legacy_to_native(target_seed,c),post_s)
 @assert max(ep,eq)<1e-8
 evpre=spectrum(y0,pre_s);evpost=spectrum(target,post_s)
 @assert maximum(real.(evpre))<0 && maximum(real.(evpost))<0
 if row["config"]=="parameters.toml";@assert c.B>0 && abs(voltages(y0,pre_s)[5])>=STUDY["initialization"]["minimum_prefault_load_voltage_pu"];end
 writecsv(joinpath(dir,"equilibria.csv"),["stage","residual","max_real_eigen","unstable_modes"],[("pre",ep,maximum(real.(evpre)),sum(real.(evpre).>1e-7)),("post",eq,maximum(real.(evpost)),sum(real.(evpost).>1e-7))])
 writedlm(joinpath(dir,"pre_root.csv"),y0,',');writedlm(joinpath(dir,"post_root.csv"),target,',')
 writedlm(joinpath(dir,"post_root_legacy.csv"),native_to_legacy(target,post_s),',')
 println("CASE_START ",tag," horizon=",h," preeig=",maximum(real.(evpre))," posteig=",maximum(real.(evpost)));flush(stdout)
 schedules=[("pre",0.,c.fault_on,p["pre_save_s"]),("fault",c.fault_on,c.clearing,p["fault_save_s"]),("post",c.clearing,c.clearing+h,p["post_save_s"])]
 parts=[];y=copy(y0);events=[];tick=time()
 for (name,a,b,step) in schedules
  s=make_stage(c,name);initial=copy(y);sol=solvepart(y,s,a,b;strict,step)
  @assert string(sol.retcode)=="Success";push!(parts,(;name,s,sol))
  push!(events,(name,maximum(abs.(initial-sol.u[1])),c.control=="VSM" ? maximum(abs.(initial[53:56]-sol.u[1][53:56])) : 0.0,sol.destats.naccept,sol.destats.nreject))
  y=copy(sol.u[end]);println("STAGE_DONE ",tag," ",name," wall_s=",time()-tick);flush(stdout)
 end
 post=parts[end];machines=classify(post.sol.t.-c.clearing,post.sol.u,post_s,target)
 writecsv(joinpath(dir,"machines.csv"),["bus","classification","turns","tail_mean_df_Hz","tail_max_abs_df_Hz","phase_error_rad","phase_width_rad","min_window_turns","max_window_turns"],machines)
 writecsv(joinpath(dir,"events.csv"),["stage","differential_jump","washout_jump","accepted_internal_steps","rejected_internal_steps"],events)
 if save
  sf=joinpath(dir,"states.csv");of=joinpath(dir,"observations.csv")
  open(sf,"w") do io
   println(io,join(vcat(["t_absolute_s","t_post_s","stage"],["x$i" for i in eachindex(y0)]),','))
   for part in parts,(t,x) in zip(part.sol.t,part.sol.u);println(io,join(vcat(Any[t,t-c.clearing,part.name],x),','));end
  end
  names=["delta_rad","df_Hz","omega_rad_s","Vc_pu","Ig_pu","If_pu","U_pu","Pcap_pu","Qcap_pu","Pterminal_pu","Qterminal_pu","ref_in_d_pu","ref_in_q_pu","ref_out_d_pu","ref_out_q_pu","limit_factor","saturated","Qf_pu","Pfilter_pu","nu_pu","washout_z","U_r_pu","U_i_pu","Ig_r_pu","Ig_i_pu"]
  maxalg=0.
  open(of,"w") do io
   println(io,join(vcat(["t_absolute_s","t_post_s","stage"],["b$(b)_$(n)" for b in BUS for n in names],"algebraic_residual"),','))
   for part in parts,(t,x) in zip(part.sol.t,part.sol.u)
    u=voltages(x,part.s);inj=zeros(ComplexF64,8);v=Any[t,t-c.clearing,part.name]
    for (j,a) in enumerate(measurements(x,part.s))
     k=13(j-1);inj[BUS[j]]=a.ig
     append!(v,[a.δ,frequency_base(c)*a.nu,c.machines[j].w0*(1+a.nu),abs(a.vc),abs(a.ig),abs(a.iff),abs(a.u),a.pcap,a.qcap,real(a.terminal),imag(a.terminal),a.ud,a.uq,a.rd,a.rq,a.factor,Int(a.factor<1),x[k+11],c.control=="Droop" ? x[k+12] : NaN,a.nu,c.control=="VSM" ? x[52+j] : NaN,real(a.u),imag(a.u),real(a.ig),imag(a.ig)])
    end
    residual=maximum(abs.((part.s.Y*u-inj)[GFMModel.NONSLACK]));maxalg=max(maxalg,residual)
    println(io,join(vcat(v,residual),','))
   end
  end
  compress(sf);compress(of)
  writecsv(joinpath(dir,"validation.csv"),["max_algebraic_residual","max_differential_jump","max_washout_jump","reltol","abstol","dtmax_s","regular_post_save_s","horizon_s","runtime_s"],[(maxalg,maximum(e[2] for e in events),maximum(e[3] for e in events),strict ? p["strict_reltol"] : p["reltol"],strict ? p["strict_abstol"] : p["abstol"],strict ? p["strict_dtmax_s"] : p["dtmax_s"],p["post_save_s"],h,time()-tick)])
 end
 open(joinpath(dir,"settings.toml"),"w") do io;TOML.print(io,Dict("case"=>row,"strict"=>strict,"actual_horizon_s"=>h));end
 println("CASE_DONE ",tag," ",join([m[2] for m in machines],',')," remote_turns=",sum(m[3] for m in machines[2:4])/3," wall_s=",time()-tick);flush(stdout)
 (;row,c,dir,parts,target,machines)
end

# Replace a case only after its complete numerical run succeeds.
function run_case(row;strict=false,horizon=nothing,save=true,output=joinpath(ROOT,"studies/time_domain/data"))
    mkpath(output)
    staging=mktempdir(output;prefix=".run-$(row["case"])-")
    destination=joinpath(output,row["case"]);previous=joinpath(staging,"previous")
    try
        result=compute_case(row;strict,horizon,save,output=staging)
        ispath(destination) && mv(destination,previous)
        try
            mv(result.dir,destination)
        catch
            ispath(previous) && mv(previous,destination)
            rethrow()
        end
        merge(result,(dir=destination,))
    finally
        rm(staging;recursive=true,force=true)
    end
end

function main()
    selection=["A","B","C"];output=joinpath(@__DIR__,"data");horizon=nothing;strict=false;i=1
    while i<=length(ARGS)
        a=ARGS[i]
        if a=="--strict";strict=true
        elseif a=="--case";i+=1;selection=split(ARGS[i],',')
        elseif a=="--data";i+=1;output=abspath(ARGS[i])
        elseif a=="--horizon";i+=1;horizon=parse(Float64,ARGS[i]);horizon>0 || error("Horizon must be positive")
        else;error("Unknown argument $a; use --case A,B,C, --strict, --horizon, --data")
        end
        i+=1
    end
    rows=readcases();issubset(Set(selection),Set(r["case"] for r in rows)) || error("Unknown case")
    for row in rows;row["case"] in selection && run_case(row;strict,horizon,output);end
end
if abspath(PROGRAM_FILE)==@__FILE__;main();end
