include("graph.jl")
include("set.jl")
include("model.jl")

using JuMP
using Gurobi

function createAuxModel(g2::myGraph, v::Int, l::Vector{Int})
    md = Model(Gurobi.Optimizer)

    set_silent(md)

    @variable(md, xAux[v:v,i in l], Bin)

    for i in 1:(length(l)-1)
        for j in (i+1):length(l)
            if hasEdge(g2,l[i],l[j])
                @constraint(md, xAux[v,l[i]]+xAux[v,l[j]]<=1)
            end
        end
    end
    @objective(md, Max, sum(xAux[v,i] for i in l))
    
    return md,xAux
end

function findIndSetLP(
            lambda::Matrix{Float64},
            md_aux,
            xAux,
            notNeig::Vector{Int},
            v::Int
    )

    @objective(md_aux, Max, sum(xAux[v,i]*lambda[v,i] for i in notNeig))
    set_silent(md_aux)
    optimize!(md_aux)
        
    S = [v]
    for i in notNeig
        if value(xAux[v,i])==1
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
                LP::Bool)

    x = value.(sol)
    # println(x)      

    lambda = zeros(g2.n,g2.n)
    for i in 1:g2.n
        for j in 1:g2.n
            if order[i]<=order[j] && !hasEdge(g2,i,j)
                lambda[i,j] = value(sol[i,j])*degree[j]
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
            S = findIndSetLP(lambda,md_aux,xAux,notNeig[v],v)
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
        
            c = @constraint(mdl, 
                sum(sol[za,za] for za in S_bar) >= # gama
                sum(degree[s]*sol[v,s] for s in S)
            )
            # println("gama = $gama, sum_s = $sum_s")
            # for i in S println("i = $i, v = $v, x$v,$i = $(x[v,i]), deg($i) = $(degree[i])") end
            # println(c)
            # println("$S, $v")
            # println("sbar = $S_bar")
            qtd += 1

            if first break end
        end
    end

    # println("end funcao\n")

    return qtd==0
end


# function cut2(g2::myGraph,
#                 md_aux_t,
#                 mdl::Model,
#                 order::Vector{Int},
#                 notNeig::Vector{Vector{Int}},
#                 Neig::Vector{Vector{Int}},
#                 degree::Vector{Int},
#                 sol
#     )

#     x = value.(sol)

#     for v in 1:g.n
#         (md_aux,xAux) = md_aux_t[v]

#         for w in 1:g.n
#             if w==v break end

#             anti = getAntiListPlus(g2,w)

#             @objective(md_aux,Max,
#                 sum(xAux[v,i]*lenght(intersect(Neig[i],anti)) for i in notNeig[v])
#             )

#             optimize!(md_aux)

            

#         end
#     end

#     return false
# end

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

    while true        
        optimize!(mdl)

        if cut1(g2,md_aux,mdl,ordering,order2,first,notNeig,deg,x,LP) break
        end
    end

    # println(value.(x))
end

