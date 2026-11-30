# One study: specified initial-state sections and physical fault trajectories.
include(joinpath(@__DIR__,"../../models/simulation.jl"))
include(joinpath(@__DIR__,"../io.jl"))
using Base.Threads
const BASIN_SETTINGS=TOML.parsefile(joinpath(@__DIR__,"settings.toml"))

function classify(t,u,s,target)
 c=s.config;rules=BASIN_SETTINGS["classification"];tail=findall(t.>=t[end]-min(rules["tail_max_s"],t[end]/rules["tail_divisor"]));out=[]
 interp(v,q)=begin i=clamp(searchsortedlast(t,q),1,length(t)-1);v[i]+(v[i+1]-v[i])*(q-t[i])/(t[i+1]-t[i]) end
 for (j,b) in enumerate(BUS)
  k=13(j-1);angle=[x[k+13] for x in u]
  df=c.control=="VSM" ? [frequency_base(c)*x[k+12] for x in u] : [frequency_base(c)*c.mp*(c.machines[j].Pset-x[k+12]) for x in u]
  shift=angle.-angle[1];turns=shift[end]/(2pi);err=abs(atan(sin(angle[end]-target[k+13]),cos(angle[end]-target[k+13])))
  width=maximum(angle[tail])-minimum(angle[tail]);fmax=maximum(abs.(df[tail]))
  windows=diff([interp(angle,q) for q in range(rules["running_tail_start"]*t[end],t[end];length=rules["running_windows"]+1)])/(2pi)
  label=if fmax<rules["recovery_df_Hz"] && err<rules["recovery_phase_rad"] && width<rules["recovery_width_rad"]
   maximum(abs.(shift))>=2pi ? "recovery_after_slip" : "recovery"
  elseif turns< -rules["running_min_turns"] && maximum(windows)< -rules["running_window_turns"] && sum(windows)/((1-rules["running_tail_start"])*t[end])< -rules["running_rate_turns_per_s"]
   "negative_running"
  elseif turns>rules["running_min_turns"] && minimum(windows)>rules["running_window_turns"] && sum(windows)/((1-rules["running_tail_start"])*t[end])>rules["running_rate_turns_per_s"]
   "positive_running"
  else;"unresolved";end
  push!(out,(b,label,turns,sum(df[tail])/length(tail),fmax,err,width,minimum(windows),maximum(windows)))
 end
 out
end


function coordinates(y,s)
    theta=sum(y[stateindices(:angle;remote=true)])/length(REMOTE)
    freq=sum(internal_frequency(y,s.config,j) for (j,b) in enumerate(BUS) if b in REMOTE)/length(REMOTE)
    theta,freq
end
function frozen_section(target,s,theta,df)
    y=copy(target);shift=theta-coordinates(target,s)[1]
    for (j,b) in enumerate(BUS)
        b in REMOTE || continue
        k=13(j-1);y[k+13]+=shift
        y[k+12]=s.config.control=="VSM" ? df/frequency_base(s.config) : s.config.machines[j].Pset-df/(frequency_base(s.config)*s.config.mp)
    end
    y
end
aggregate_label(labels,success=true)=!success ? "numerical_failure" : all(l in ["recovery","recovery_after_slip"] for l in labels) ? "recovery" : "negative_running" in labels ? "negative_running" : "positive_running" in labels ? "positive_running" : "unresolved"

const TIME_DOMAIN_DATA=joinpath(ROOT,"studies/time_domain/data")
function projection(path,parts)
    writecsv(path,vcat(["sweep","duration_s","fault_G_pu","t_post_s","stage","theta_rad","df_Hz"],
        ["b$(b)_delta_rad" for b in BUS],["b$(b)_df_Hz" for b in BUS]),parts)
end
function trajectories(row,settings,dir,horizon)
    base=load_config(PARAMETERS_FILE,row);case=row["case"]
    initial=vec(readdlm(joinpath(TIME_DOMAIN_DATA,case,"pre_root.csv"),',',Float64))
    target=vec(readdlm(joinpath(TIME_DOMAIN_DATA,case,"post_root.csv"),',',Float64))
    strict=settings["strict"];records=[]
    for duration in settings["fault_durations_s"]
        c=Config(base.control,base.mp,base.taup,base.H,base.D1,base.D2,base.wd,base.machines,base.lines,base.G,base.B,
            settings["fault_conductance_pu"],base.fault_on,base.fault_on+duration)
        faultstage=make_stage(c,"fault");poststage=make_stage(c,"post")
        fault=solvepart(initial,faultstage,0.,duration;strict,step=STUDY["solver"]["fault_save_s"])
        @assert string(fault.retcode)=="Success"
        post=solvepart(fault.u[end],poststage,0.,horizon;strict,step=STUDY["solver"]["post_save_s"])
        @assert string(post.retcode)=="Success" && post.u[1]==fault.u[end]
        lines=[]
        for (stage,sol,offset,system) in [("fault",fault,-duration,faultstage),("post",post,0.,poststage)]
            for (t,y) in zip(sol.t,sol.u)
                angles=y[stateindices(:angle)];frequency=[internal_frequency(y,c,j) for j in eachindex(BUS)]
                push!(lines,("duration",duration,c.faultG,t+offset,stage,coordinates(y,system)...,angles...,frequency...))
            end
        end
        name="$(case)_duration_$(duration).csv";projection(joinpath(dir,name),lines)
        machines=classify(post.t,post.u,poststage,target)
        push!(records,(case,duration,c.faultG,horizon,aggregate_label([m[2] for m in machines]),[m[2] for m in machines]...))
        println("TRAJECTORY ",case," duration=",duration," ",records[end][5]);flush(stdout)
    end
    writecsv(joinpath(dir,"trajectories_$(case).csv"),["case","duration_s","fault_G_pu","horizon_s","classification","bus1","bus2","bus3","bus7"],records)
end
function section_points(row,points,settings,dir,horizon,limit)
    c=load_config(PARAMETERS_FILE,row);s=make_stage(c,"post")
    target=vec(readdlm(joinpath(TIME_DOMAIN_DATA,row["case"],"post_root.csv"),',',Float64))
    jobs=filter(p->p["case"]==row["case"],readcases(points));isempty(jobs) && error("No section points for $(row["case"])")
    limit===nothing || (jobs=jobs[1:min(limit,length(jobs))])
    results=Vector{Any}(undef,length(jobs))
    Threads.@threads :dynamic for i in eachindex(jobs)
        p=jobs[i];theta=parse(Float64,p["angle_rad"]);df=parse(Float64,p["frequency_deviation_hz"])
        y=frozen_section(target,s,theta,df)
        changed=vcat(stateindices(:angle;remote=true),stateindices(:frequency;remote=true))
        @assert y[setdiff(eachindex(y),changed)]==target[setdiff(eachindex(y),changed)]
        sol=solvepart(y,s,0.,horizon;strict=settings["strict"],step=.2)
        ok=string(sol.retcode)=="Success";machines=classify(sol.t,sol.u,s,target)
        results[i]=(row["case"],theta,df,aggregate_label([m[2] for m in machines],ok),horizon,string(sol.retcode),y...,sol.u[end]...)
    end
    writecsv(joinpath(dir,"section_$(row["case"]).csv"),vcat(["case","angle_rad","frequency_deviation_hz","classification","horizon_s","retcode"],
        ["initial_x$i" for i in eachindex(target)],["final_x$i" for i in eachindex(target)]),results)
end
function main()
    settings=BASIN_SETTINGS;selection=[settings["case"]]
    mode="all";points=joinpath(@__DIR__,"data/points.csv");output=joinpath(@__DIR__,"data");horizon=settings["horizon_s"];limit=nothing;i=1
    while i<=length(ARGS)
        a=ARGS[i];i+=1;i<=length(ARGS) || error("Missing value for $a")
        v=ARGS[i]
        if a=="--case";selection=split(v,',')
        elseif a=="--mode";mode=v
        elseif a=="--points";points=abspath(v)
        elseif a=="--data";output=abspath(v)
        elseif a=="--horizon";horizon=parse(Float64,v)
        elseif a=="--limit";limit=parse(Int,v)
        else;error("Unknown argument $a")
        end;i+=1
    end
    mode in ["all","section","trajectories"] || error("Use --mode all, section or trajectories")
    horizon>0 || error("Horizon must be positive")
    mode in ["all","section"] && !isfile(points) && error("Missing 376-point archive: import it with python studies/basin/import_data.py ARCHIVE, or supply --points FILE. Use --mode trajectories to recompute paths without the archive.")
    rows=readcases();issubset(Set(selection),Set(r["case"] for r in rows)) || error("Unknown case")
    for row in rows
        row["case"] in selection || continue
        dir=joinpath(output,row["case"])
        prepare_output(dir,row;kind="basin",section="studies/basin/settings.toml",options=Dict("mode"=>mode,"horizon_s"=>horizon,"point_limit"=>limit===nothing ? "all" : limit,"point_file"=>mode=="trajectories" ? "none" : points))
        if mode in ["all","section"]
            section_points(row,points,settings,dir,horizon,limit)
        end
        mode in ["all","trajectories"] && trajectories(row,settings,dir,horizon)
    end
end
if abspath(PROGRAM_FILE)==@__FILE__;main();end
