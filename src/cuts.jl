include("graph.jl")
include("set.jl")
include("model.jl")

using JuMP
using Gurobi

function createAuxModel(g2::myGraph, v::Int, l::Vector{Int}, w::Int=-1)
    md = Model(Gurobi.Optimizer)

    set_silent(md)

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
            md_aux,
            xAux,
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

    # println(lambda)
    # println("size = $(length(lambda))")
    
    while length(candidates)>0
        nx::Int = -1
        val::Float64 = -1
        
        for i in candidates
            # println(i)
            if lambda[v,i]>val
                val = lambda[v,i]
                nx = i
            end
        end
        # exit(0)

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


function cut1(g2::myGraph,
                md_aux_t,
                mdl::Model,
                order::Vector{Int},
                order2::Vector{Tuple{Int,Int}},
                first::Bool,
                notNeig::Vector{Vector{Int}},
                degree::Vector{Int},
                sol,
                LP::Bool,
                x,
                userCut::Bool = false,
                cb_data=devnull)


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
        v = order2[g2.n-k+1][2]
        if length(notNeig[v])==0 continue end

        S = devnull
        
        if LP
            (md_aux,xAux) = md_aux_t[v]
            S = findIndSetLP1(lambda,md_aux,xAux,notNeig[v],v)
        else
            S = findIndSetGreedy(g2,lambda,notNeig[v],v,degree)
        end

        sum_s = sum([value(x[v,s])*degree[s] for s in S])

        S_bar = []
        for i in 1:g2.n
            if i!=v
                push!(S_bar,i)
            end
        end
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

            if first break end
        end
    end

    return qtd==0
end

############ END FIRST CUT ############



############ BEGIN SECOND CUT ############

function findIndSet2(
            g::myGraph,
            g2::myGraph,
            order::Vector{Int},
            md_aux,
            xAux,
            mainSol,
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


function cut2(  g::myGraph,
                g2::myGraph,
                md_aux_t,
                mdl::Model,
                order::Vector{Int},
                order2::Vector{Tuple{Int,Int}},
                notNeig::Vector{Vector{Int}},
                sol,
                x,
                userCut::Bool = false,
                cb_data=devnull
    )
    
    for k in 1:g.n
        v = order2[g2.n-k+1][2]
        if length(notNeig[v])==0 continue end

        for k2 in 1:g.n
            w = order2[g.n-k2+1][2]

            if v==w || length(notNeig[w])==0 continue end

            md_aux,xAux = md_aux_t[(v,w)]

            S = findIndSet2(g,g2,order,md_aux,xAux,x,notNeig[v],v,w)

            # left <= right
            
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

                return false
            end
        end
    end

    return true
end

############ END SECOND CUT ############



############ BEGIN OPTIMIZATION SECTION ############


# this function:
# 1 - optimize the model
# 2 - tries to add user cuts. if it finds any valid
#     cut that increases the answer, adds it and returns to step 1
function run(g::myGraph, mdl::Model, pm, ordering::Vector{Int},x)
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

    
    while true
        optimize!(mdl)
        copy = value.(x)
        b = true
        
        if length(ARGS)==6
            b = b && cut1(g2,md_aux,mdl,ordering,order2,first,notNeig,deg,x,LP,copy)
        end
        
        if cut2(g,g2,md_aux2,mdl,ordering,order2,notNeig,x,copy)==false
            b = false
        end

        if b break end
    end
end


# this function creates the callback function, and optimize the model with it
function optimizeWithCuts(g::myGraph, mdl::Model, pm, ordering::Vector{Int},x)
    order2 = [(ordering[i],i) for i in 1:g.n]
    sort!(order2)

    # set_silent(mdl)
    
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

    
    function callBackFunction(cb_data)
        status = callback_node_status(cb_data, mdl)
        if status != MOI.CALLBACK_NODE_STATUS_FRACTIONAL
            return
        end

        x_copy = callback_value.(Ref(cb_data), x)

        cut1(g2,md_aux,mdl,ordering,order2,first,notNeig,deg,x,LP,x_copy,true,cb_data)
        # cut2(g,g2,md_aux2,mdl,ordering,order2,notNeig,x,x_copy,true,cb_data)
    end

    set_attribute(mdl, "PreCrush", 1)
    set_attribute(mdl, MOI.UserCutCallback(), callBackFunction)
    optimize!(mdl)

end

############ END OPTIMIZATION SECTION ############
