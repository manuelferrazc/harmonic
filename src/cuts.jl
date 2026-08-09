include("graph.jl")
include("set.jl")
include("model.jl")
include("params.jl")

using JuMP
using Gurobi

const GRB_ENV = Gurobi.Env()

mutable struct OptArgs
    qtd_skipped::Int64
    to_skip::Int64
end

function createAuxModel(g2::myGraph, v::Int, l::Vector{Int}, w::Int=-1)
    global GRB_ENV
    md = Model(() -> Gurobi.Optimizer(GRB_ENV))

    @variable(md, xAux[i in l; i!=w], Bin)

    for i in 1:(length(l)-1)
        if l[i]==w continue end

        for j in (i+1):length(l)
            if l[j]==w continue end

            if hasEdge(g2,l[i],l[j])
                @constraint(md, xAux[l[i]]+xAux[l[j]]<=1)
            end
        end
    end
    
    @objective(md, Max, sum(xAux[i] for i in l if i!=w))
    return md,xAux
end

############ BEGIN FIRST CUT ############

function findIndSetLP1(
    lambda::Matrix{Float64},
    md_aux::Model,
    xAux::JuMP.Containers.SparseAxisArray{VariableRef, 1, Tuple{Int64}},
    notNeig::Vector{Int},
    v::Int
)
    @objective(md_aux, Max, sum(xAux[i]*lambda[v,i] for i in notNeig))
    set_silent(md_aux)
    optimize!(md_aux)
        
    S = [v]
    for i in notNeig
        if value(xAux[i])==1
            push!(S,i)
        end
    end
    
    return S
end

function findIndSetGreedy(
    g2::myGraph,
    lambda::Matrix{Float64},
    notNeig::Vector{Int},
    v::Int,
    degree::Vector{Int}
)
    S = [v]

    candidates = Set{Int}()
    for i in notNeig
        if lambda[v,i]>-0.5 && degree[i]>0
            push!(candidates,i)
        end
    end

    while length(candidates)>0
        nx::Int = -1
        val::Float64 = -1
        
        for i in candidates
            if lambda[v,i]>val
                val = lambda[v,i]
                nx = i
            end
        end

        push!(S,nx)
        delete!(candidates,nx)
        
        for j in 1:g2.n
            if hasEdge(g2,nx,j)
                delete!(candidates,j)
            end
        end
    end

    return S
end


function cut1(
    g::myGraph,
    g2::myGraph,
    md_aux_t::Vector{Tuple{Model,JuMP.Containers.SparseAxisArray{VariableRef,1,Tuple{Int64}}}},
    mdl::Model,
    order::Vector{Int},
    order2::Vector{Tuple{Int,Int}},
    pm::Dict{String, Any},
    notNeig::Vector{Vector{Int}},
    degree::Vector{Int},
    sol::JuMP.Containers.SparseAxisArray{VariableRef, 2, Tuple{Int64, Int64}},
    x::JuMP.Containers.SparseAxisArray{Float64, 2, Tuple{Int64, Int64}},
    opt_args::OptArgs,
    userCut::Bool = false,
    cb_data::Gurobi.CallbackData=devnull
)
    if opt_args.qtd_skipped==opt_args.to_skip
        opt_args.qtd_skipped = 0
    else
        opt_args.qtd_skipped += 1
        return 0
    end
    g2 = N2(g)
    lambda = zeros(g2.n,g2.n)
    for i in 1:g2.n
        for j in 1:g2.n
            if order[i]<=order[j] && !hasEdge(g2,i,j)
                lambda[i,j] = value(x[i,j])*degree[j]
            else
                lambda[i,j] = -1
            end
        end
    end

    qtd::Int = 0

    for k in 1:g2.n
        if k/g2.n>pm["fraction_vertices"] break end

        v = order2[g2.n-k+1][2]
        if length(notNeig[v])==0 continue end

        S = devnull
        
        if pm["search"]=="LP"
            (md_aux,xAux) = md_aux_t[v]
            S = findIndSetLP1(lambda,md_aux,xAux,notNeig[v],v)
        else
            S = findIndSetGreedy(g2,lambda,notNeig[v],v,degree)
        end

        sum_s = sum([value(x[v,s])*degree[s] for s in S])

        neig_S = []
        for s in S
            union!(neig_S,getNeigList(g,s))
        end

        S_bar = copy(neig_S)
        for s in neig_S
            union!(S_bar,toList(getAntiMinus(g2,s,order)))
        end

        setdiff!(S_bar,[v])
        
        if length(S_bar)==0 continue end
        gama = sum([value(x[z,z]) for z in S_bar])
        
        if gama < sum_s - 1e-4
            qtd += 1
        
            if userCut
                c = @build_constraint(
                    sum(sol[za,za] for za in S_bar) >= # gama
                    sum(degree[s]*sol[v,s] for s in S)
                )

                JuMP.MOI.submit(mdl, MOI.UserCut(cb_data), c)
            else 
                c = @constraint(mdl, 
                    sum(sol[za,za] for za in S_bar) >= # gama
                    sum(degree[s]*sol[v,s] for s in S)
                )
            end

            if pm["all_vertices"]==0 break end
        end
    end

    return qtd
end

############ END FIRST CUT ############



############ BEGIN SECOND CUT ############

function findIndSet2(
    g::myGraph,
    g2::myGraph,
    order::Vector{Int},
    md_aux::Model,
    xAux::JuMP.Containers.SparseAxisArray{VariableRef, 1, Tuple{Int64}},
    mainSol::JuMP.Containers.SparseAxisArray{Float64, 2, Tuple{Int64, Int64}},
    notNeig::Vector{Int},
    v::Int,
    w::Int
)
    sum_x::Vector{Float64} = zeros(g.n)
    for i in notNeig
        if i==w continue end
        for u in getNeigList(g,i)
            if u!=w && order[w]<order[u] && (!hasEdge(g2,u,w))
                sum_x[i]+=mainSol[w,u]
            end
        end
    end

    @objective(md_aux, Max, sum(xAux[i]*sum_x[i] for i in notNeig if i!=w))
    optimize!(md_aux)
        
    S = []
    for i in notNeig
        if i!=w && value(xAux[i])==1
            push!(S,i)
        end
    end
    
    return S
end


function cut2(
    g::myGraph,
    g2::myGraph,
    md_aux_t::Dict{Tuple{Int64, Int64}, Tuple{Model, JuMP.Containers.SparseAxisArray{VariableRef, 1, Tuple{Int64}}}},
    mdl::Model,
    pm::Dict{String,Any},
    order::Vector{Int},
    order2::Vector{Tuple{Int,Int}},
    notNeig::Vector{Vector{Int}},
    sol::JuMP.Containers.SparseAxisArray{VariableRef, 2, Tuple{Int64, Int64}},
    x::JuMP.Containers.SparseAxisArray{Float64, 2, Tuple{Int64, Int64}},
    opt_args::OptArgs,
    userCut::Bool = false,
    cb_data::Gurobi.CallbackData=devnull
)
    if opt_args.qtd_skipped==opt_args.to_skip
        opt_args.qtd_skipped = 0
    else
        opt_args.qtd_skipped += 1
        return 0
    end

    cuts::Int64 = 0

    for k in 1:g.n
        if k/g2.n>pm["fraction_vertices"] break end
        v = order2[g2.n-k+1][2]
        if length(notNeig[v])==0 continue end

        for k2 in 1:g.n
            w = order2[g.n-k2+1][2]
            if v==w || length(notNeig[w])==0 continue end

            md_aux,xAux = md_aux_t[(v,w)]
            S = findIndSet2(g,g2,order,md_aux,xAux,x,notNeig[v],v,w)
            setLeft = []
            
            for s in S
                for u in intersect(getNeigList(g,s),notNeig[w])
                    push!(setLeft,u)
                end
            end
            
            if length(setLeft)==0 continue end

            left::Float64 = sum(x[w,u] for u in setLeft) - 1e-4
            right::Float64 = length(S)+1

            for s in S
                right -= x[v,s]
            end

            if left > right
                if userCut
                    c = @build_constraint(
                        sum(sol[w,u] for u in setLeft) <=
                        length(S) + 1 - sum(sol[v,s] for s in S)
                    )

                    JuMP.MOI.submit(mdl, MOI.UserCut(cb_data), c)
                else 
                    c = @constraint(mdl,
                        sum(sol[w,u] for u in setLeft) <=
                        length(S) + 1 - sum(sol[v,s] for s in S)
                    )
                end

                cuts += 1
                
                if pm["all_vertices"]==0
                    return cuts
                end
            end
        end
    end

    return cuts
end

############ END SECOND CUT ############



############ BEGIN OPTIMIZATION SECTION ############


# this function:
# 1 - optimize the model
# 2 - tries to add user cuts. if it finds any valid
#     cut that makes the current solution invalid, adds it and returns to step 1
function run(
    g::myGraph,
    mdl::Model,
    pm::Dict{String, Any},
    ordering::Vector{Int},
    x::JuMP.Containers.SparseAxisArray{VariableRef, 2, Tuple{Int64, Int64}}
)
    order2 = [(ordering[i],i) for i in 1:g.n]
    sort!(order2)

    set_silent(mdl)
    g2 = N2(g)
    
    notNeig::Vector{Vector{Int}} = [getAntiListPlus(g2,i,ordering) for i in 1:g.n]
    md_aux = devnull

    deg = [degree(g,i) for i in 1:g.n]

    first = true
    if pm.all=="1" first = false end

    LP = true
    if pm.greedy=="1" LP = false
    else md_aux = [createAuxModel(g2,i,notNeig[i]) for i in 1:g.n]
    end

    md_aux2 = Dict((i,j) => createAuxModel(g2,i,notNeig[i],j)
                for i in 1:g.n,j in 1:g.n if i!=j)

    cuts::Int = 0

    opt_args = OptArgs(pm.skip_vertices,pm.skip_vertices,pm.fraction_vertices)

    while true
        optimize!(mdl)
        copy = value.(x)
        qtd::Int = 0        
        
        if pm.which_cut==1
            qtd += cut1(g2,md_aux,mdl,ordering,order2,first,notNeig,deg,x,opt_args,LP,copy)
        else 
            qtd += cut2(g,g2,md_aux2,mdl,ordering,order2,notNeig,opt_args,x,copy)
        end

        if qtd==0 break end
        cuts += qtd
    end

    return cuts
end


# this function creates the callback function, and optimize the model with it
function optimizeWithCut1(
    g::myGraph,
    mdl::Model,
    pm::Dict{String, Any},
    ordering::Vector{Int},
    x::JuMP.Containers.SparseAxisArray{VariableRef, 2, Tuple{Int64, Int64}}
)
    order2 = [(ordering[i],i) for i in 1:g.n]
    sort!(order2)

    # set_silent(mdl) 
    g2 = N2(g)
    
    notNeig::Vector{Vector{Int}} = [getAntiListPlus(g2,i,ordering) for i in 1:g.n]
    md_aux = devnull

    deg = [degree(g,i) for i in 1:g.n]

    md_aux = [createAuxModel(g2,i,notNeig[i]) for i in 1:g.n]

    cuts::Int = 0
    opt_args = OptArgs(pm["skip_vertices"],pm["skip_vertices"])

    function callBackFunction(cb_data)
        status = callback_node_status(cb_data, mdl)
        if status != MOI.CALLBACK_NODE_STATUS_FRACTIONAL
            return
        end

        x_copy = callback_value.(Ref(cb_data), x)
        cuts += cut1(g,g2,md_aux,mdl,ordering,order2,pm,notNeig,deg,x,x_copy,opt_args,true,cb_data)
    end

    set_attribute(mdl, "PreCrush", 1)
    set_attribute(mdl, MOI.UserCutCallback(), callBackFunction)
    optimize!(mdl)

    return cuts

end

function optimizeWithCut2(
    g::myGraph,
    mdl::Model,
    pm::Dict{String, Any},
    ordering::Vector{Int},
    x::JuMP.Containers.SparseAxisArray{VariableRef, 2, Tuple{Int64, Int64}}
)
    order2 = [(ordering[i],i) for i in 1:g.n]
    sort!(order2)

    # set_silent(mdl) 
    g2 = N2(g)
    
    notNeig::Vector{Vector{Int}} = [getAntiListPlus(g2,i,ordering) for i in 1:g.n]

    md_aux = Dict((i,j) => createAuxModel(g2,i,notNeig[i],j)
                for i in 1:g.n,j in 1:g.n if i!=j)

    cuts::Int = 0
    opt_args = OptArgs(pm["skip_vertices"],pm["skip_vertices"])

    function callBackFunction(cb_data)
        status = callback_node_status(cb_data, mdl)
        if status != MOI.CALLBACK_NODE_STATUS_FRACTIONAL
            return
        end

        x_copy = callback_value.(Ref(cb_data), x)

        cuts += cut2(g,g2,md_aux,mdl,pm,ordering,order2,notNeig,x,x_copy,opt_args,true,cb_data)
    end

    set_attribute(mdl, "PreCrush", 1)
    set_attribute(mdl, MOI.UserCutCallback(), callBackFunction)
    optimize!(mdl)

    return cuts
end

############ END OPTIMIZATION SECTION ############
