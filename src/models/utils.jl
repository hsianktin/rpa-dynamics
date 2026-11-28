# Lattice helpers shared by the full model
# Reads: none. Writes: none.
#
using Random
using StatsBase
using DelimitedFiles

# state represents DNA of length L, 0 for one unoccupied site and ±1 for one occuiped site (± for different proteins).
# by default ℓ₁ = 30, ℓ₂ = 20

function I(i,n) # coordinates of proteins of length n, starting from i.
    [j for j in i:i+n-1]
end

function gaps_count(state,x,type="cumulative") # count the number of gaps of size x
    if type == "cumulative"
        L = length(state)
        count_1 = 0
        for i = 1:L-x+1
            if sum([abs(y) for y in state[i:i+x-1]]) == 0
                count_1 += 1
            end
        end
        return count_1
    else
        gaps = Array{Int32,1}()
        temp = 0
        blank_flag = false
        L = length(state)
        for i in 1:L
            if blank_flag
                if state[i] == 0
                    temp += 1
                else
                    push!(gaps,temp)
                    temp = 0
                    blank_flag = false
                end
            else
                if state[i] == 0
                    temp += 1
                    blank_flag = true
                end
            end
        end
        if blank_flag
            if state[L] == 0
                push!(gaps,temp)
            end
        end
        return gaps
    end
end

function C(n, state,L) # combinatorics to calculate available sites of consecutively n unoccupied nucleotides.
    temp  = 0
    for i in 1:L-n+1
        if sum(abs.(state[I(i,n)])) == 0
            temp += 1
        end
    end
    return temp
end

function v_on(state,k_on,l,L) # calculate v_on
    k_on * C(l,state,L)
end

function Lift_1(n, state, L) # reaction of protein binding of type 1.
    j = rand(1:C(n,state,L)) 
    I_D = [k for k in 1:n] 
    temp  = 0
    for i in 1:L-n+1 
        if sum(abs.(state[I(i,n)])) == 0 
            temp += 1
        end
        if temp == j 
            I_D = I(i,n)
            break
        end
    end
    state[I_D] = ones(n)
end

function Lift_2(n, state, L) # reaction of protein binding of type 1.
    j = rand(1:C(n,state,L)) 
    I_D = [k for k in 1:n] 
    temp  = 0
    for i in 1:L-n+1
        if sum(abs.(state[I(i,n)])) == 0 
            temp += 1
        end
        if temp == j
            I_D = I(i,n)
            break
        end
    end
    state[I_D] = -ones(n) # type 2 protein, marked by -1.
end

function find_protein_position_1(n,state) 
    temp = 0
    temp_dict = Array{Int64,1}()
    i = 1
    while i + n - 1 < size(state)[1] + 1 
        if sum(state[I(i,n)]) == n
            temp += 1
            push!(temp_dict,i)
            i += n # must skip the rest of the proteins
        else
            i += 1
        end
        
    end
    return temp_dict 
end

function find_protein_position_2(n,state) 
    temp = 0
    temp_dict = Array{Int64,1}()
    i = 1
    while i + n - 1 < size(state)[1] + 1
        if sum(state[I(i,n)]) == -n # assuming that type 2 protein is marked by -1.
            temp += 1
            push!(temp_dict,i)
            i += n # must skip the rest of the proteins
        else
            i += 1
        end
        
    end
    return temp_dict 
end

function v_detach(protein_position,k_off) # Detachment rate.
    return size(protein_position)[1] * k_off
end

function Detach(protein_position,state,l) # reaction of detachment.
    Total = size(protein_position)[1]
    rd = rand(1:Total)
    state[I(protein_position[rd],l)] = zeros(l)
end

function transition_from_1_to_2(protein_position_1,ℓ₁,ℓ₂,state) # state transition from ℓ₁ mode to ℓ₂ mode. **ASSUME THAT L1 >L2**
    temp_selector=rand(1:length(protein_position_1))
    state[I(protein_position_1[temp_selector],ℓ₂)].=-1
    state[I(protein_position_1[temp_selector]+ℓ₂,ℓ₁-ℓ₂)] .=0
end

function v_transition_from_1_to_2(protein_position_1,ℓ₁,ℓ₂,state,v_open)# rate of state transition from ℓ₁ mode to ℓ₂ mode. **ASSUME THAT L1 >L2**
    return v_open*length(protein_position_1)
end

function transition_from_2_to_1(protein_position_2,ℓ₁,ℓ₂,state)
    lut_available = Array{Int,1}()
    for i in protein_position_2
        if i+ℓ₁-1 <= length(state)
            if state[I(i+ℓ₂,ℓ₁-ℓ₂)] == zeros(ℓ₁-ℓ₂)
                push!(lut_available,i)
            end
        end
    end
    temp_selector=rand(1:length(lut_available))
    state[I(lut_available[temp_selector],ℓ₁)].=1
end

function v_transition_from_2_to_1(protein_position_2,ℓ₁,ℓ₂,state,v_close)
    lut_available = Array{Int,1}()
    for i in protein_position_2
        if i+ℓ₁-1 <= length(state)
            if state[I(i+ℓ₂,ℓ₁-ℓ₂)] == zeros(ℓ₁-ℓ₂)
                push!(lut_available,i)
            end
        end
    end
    return v_close*length(lut_available)
end

function v_diffuse(protein_position,L,l,D,state) # diffusion rate.
    temp = 0
    for i in 1:size(protein_position)[1] # adjacent proteins and the boundary of DNA will prevent diffusion to the particular site.
        if protein_position[i] != L-l+1
            if state[protein_position[i]+l] == 0
                temp+=1
            end
        end
        if protein_position[i] !=1
            if state[protein_position[i]-1] == 0
                temp+=1
            end
        end
    end
    return temp*D
end


function Diffuse_1(protein_position_1,state,L,l) # diffuse of type 1 protein.
    left_move = Array{Int64,1}() 
    right_move = Array{Int64,1}()
    for i in 1:size(protein_position_1)[1]
        if protein_position_1[i] != L-l+1
            if state[protein_position_1[i]+l] == 0
                push!(right_move,i)
            end
        end
        if protein_position_1[i] !=1
            if state[protein_position_1[i]-1] == 0
                push!(left_move,i)
            end
        end
    end
    Length = size(left_move)[1] + size(right_move)[1] # total number of possible diffusive moves.
    j = rand(1:Length) # randomly select one of the possible moves.
    if j > size(left_move)[1] # go right
        j = j - size(left_move)[1] 
        state[I(protein_position_1[right_move[j]],l)] = zeros(l)
        state[I(protein_position_1[right_move[j]]+1,l)] = ones(l)
    else
        state[I(protein_position_1[left_move[j]],l)] = zeros(l)
        state[I(protein_position_1[left_move[j]]-1,l)] = ones(l)
    end
end

function Diffuse_2(protein_position_2,state,L,l)
    left_move = Array{Int64,1}() 
    right_move = Array{Int64,1}()
    for i in 1:size(protein_position_2)[1]
        if protein_position_2[i] != L-l+1
            if state[protein_position_2[i]+l] == 0
                push!(right_move,i)
            end
        end
        if protein_position_2[i] !=1
            if state[protein_position_2[i]-1] == 0
                push!(left_move,i)
            end
        end
    end
    Length = size(left_move)[1] + size(right_move)[1] 
    j = rand(1:Length)
    if j > size(left_move)[1] 
        j = j - size(left_move)[1] 
        state[I(protein_position_2[right_move[j]],l)] = zeros(l)
        state[I(protein_position_2[right_move[j]]+1,l)] = -ones(l)
    else
        state[I(protein_position_2[left_move[j]],l)] = zeros(l)
        state[I(protein_position_2[left_move[j]]-1,l)] = -ones(l)
    end
end
# possible facilitated detachment due to diffusion.
function Diffuse_Kick_Rate(k_off_0,D,l,protein_position) 
    # record pairs of adjacent protein
    Pairs = Array{Int64,1}[]
    i = 1
    while i < size(protein_position)[1]
        if protein_position[i+1] - protein_position[i] == l
            push!(Pairs, [i,i+1])
        end
        i+=1
    end
    # facilitated rate
    v_dk = k_off_0*2/3
    return v_dk*size(Pairs)[1]
end

function Diffuse_Kick(l,protein_position,state)
    # record pairs of adjacent protein
    Pairs = Array{Int64,1}[]
    i = 1
    while i < size(protein_position)[1]
        if protein_position[i+1] - protein_position[i] == l
            push!(Pairs, [i,i+1])
        end
        i+=1
    end
    # facilitated rate
    d1 = rand(1:size(Pairs)[1])
    state[I(protein_position[Pairs[d1][1]],l)] = zeros(l)    
    state[I(protein_position[Pairs[d1][2]],l)] = zeros(l)
    state[I(floor(Int,(protein_position[Pairs[d1][1]]+protein_position[Pairs[d1][2]])/2),l)] = ones(l)
end

function char_select(i)
    if i == 1
        return "="
    elseif i == 0
        return "-"
    end
end
# if to record gaps. Either record gaps cumulatively or exactly.
function Simulate(v_open,v_close,k_on_1,k_off_1,k_on_2,k_off_2,D1,D2,L,ℓ₁,ℓ₂,ΔT,Time,Length,Gaps,state_1,state_2,state,type)
    t = Time[end]
    Δt = 0
    rough_progress_0 = 0
    while Δt < ΔT
        protein_position_1 = find_protein_position_1(ℓ₁,state)
        protein_position_2 = find_protein_position_2(ℓ₂,state)
        V_on_1 = v_on(state,k_on_1,ℓ₁,L)
        V_on_2 = v_on(state,k_on_2,ℓ₂,L)
        V_sc_1 = v_transition_from_1_to_2(protein_position_1,ℓ₁,ℓ₂,state,v_open)
        V_sc_2 = v_transition_from_2_to_1(protein_position_2,ℓ₁,ℓ₂,state,v_close)
        V_off_1 = v_detach(protein_position_1, k_off_1)
        V_off_2 = v_detach(protein_position_2, k_off_2)
        V_d_1 = v_diffuse(protein_position_1,L,ℓ₁,D1,state)
        V_d_2 = v_diffuse(protein_position_2,L,ℓ₂,D2,state)
        V_sc = V_sc_1 + V_sc_2
        V_on = V_on_1 + V_on_2
        V_d = V_d_1 + V_d_2
        V_off = V_off_1 + V_off_2
        v = V_on + V_d + V_off + V_sc
        if v == 0
            break
        end
        on_off_over_diffuse = V_d / (V_on + V_d + V_off + V_sc)
        on_over_off = (V_d+V_off) / (V_on + V_d + V_off + V_sc)
        sc_over_on = (V_on + V_d + V_off)/ (V_on + V_d + V_off + V_sc)
        d1 = rand()
        δt = randexp(1)[1]/(V_on + V_d + V_off + V_sc)
        if d1 > sc_over_on
            d2 = rand()
            if d2 > V_sc_1/(V_sc)
                transition_from_2_to_1(protein_position_2,ℓ₁,ℓ₂,state)
            else
                transition_from_1_to_2(protein_position_1,ℓ₁,ℓ₂,state)
            end
        elseif d1 > on_over_off
            if V_on_1 == 0
                Lift_2(ℓ₂,state,L)
            elseif V_on_2 == 0
                Lift_1(ℓ₁,state,L)
            else
                one_over_two = V_on_2/V_on
                d2 = rand()
                if d2 > one_over_two
                    Lift_1(ℓ₁,state,L)
                else
                    Lift_2(ℓ₂,state,L)
                end
            end
        elseif d1 > on_off_over_diffuse
            if V_off_1 == 0
                Detach(protein_position_2,state,ℓ₂)
            elseif V_off_2 == 0
                Detach(protein_position_1,state,ℓ₁)
            else
                one_over_two = V_off_2/V_off
                d2 = rand()
                if d2 > one_over_two
                    Detach(protein_position_1,state,ℓ₁)
                else 
                    Detach(protein_position_2,state,ℓ₂)
                end
            end
        else
            if V_d_1 == 0
                Diffuse_2(protein_position_2,state,L,ℓ₂)
            elseif V_d_2 == 0
                Diffuse_1(protein_position_1,state,L,ℓ₁)
            else
                one_over_two = V_d_2/V_d
                d2 = rand()
                if d2 > one_over_two
                    Diffuse_1(protein_position_1,state,L,ℓ₁)
                else
                    Diffuse_2(protein_position_2,state,L,ℓ₂)
                end
            end
        end
        Δt = Δt + δt
        t = t + δt
        push!(Time,t)
        push!(Length,sum([abs(i) for i in state])/(L))
        push!(state_1,sum([1 for i in state if i==1])/L)
        push!(state_2,sum([1 for i in state if i==-1])/L)
        if type == "cumulative"
            for j = 1:(ℓ₁+ℓ₂)
                push!(Gaps[j],gaps_count(state,j,type))
            end
        else
            push!(Gaps,gaps_count(state,0,type))
        end
    end
end
# if not to record gap. Will be faster.
function Simulate(v_open,v_close,k_on_1,k_off_1,k_on_2,k_off_2,D1,D2,L,ℓ₁,ℓ₂,ΔT,Time,Length,state_1,state_2,state)
    t = Time[end]
    Δt = 0
    Vs = []
    p1s = []
    p2s = []
    n1s = []
    n2s = []
    n1 = 0
    n2 = 0
    while Δt < ΔT
        protein_position_1 = find_protein_position_1(ℓ₁,state)
        protein_position_2 = find_protein_position_2(ℓ₂,state)
Reactions! = [
            state -> Lift_1(ℓ₁,state,L), # V_on_1
            state -> Lift_2(ℓ₂,state,L), # V_on_2
            state -> transition_from_1_to_2(protein_position_1,ℓ₁,ℓ₂,state), # V_sc_1
            state -> transition_from_2_to_1(protein_position_2,ℓ₁,ℓ₂,state), # V_sc_2
            state -> Detach(protein_position_1,state,ℓ₁), # V_off_1
            state -> Detach(protein_position_2,state,ℓ₂), # V_off_2
            state -> Diffuse_1(protein_position_1,state,L,ℓ₁), # V_d_1
            state -> Diffuse_2(protein_position_2,state,L,ℓ₂) 
        ]
        V_on_1 = v_on(state,k_on_1,ℓ₁,L)
        V_on_2 = v_on(state,k_on_2,ℓ₂,L)
        V_sc_1 = v_transition_from_1_to_2(protein_position_1,ℓ₁,ℓ₂,state,v_open)
        V_sc_2 = v_transition_from_2_to_1(protein_position_2,ℓ₁,ℓ₂,state,v_close)
        V_off_1 = v_detach(protein_position_1, k_off_1)
        V_off_2 = v_detach(protein_position_2, k_off_2)
        V_d_1 = v_diffuse(protein_position_1,L,ℓ₁,D1,state)
        V_d_2 = v_diffuse(protein_position_2,L,ℓ₂,D2,state)
Rates =[
            V_on_1,
            V_on_2,
            V_sc_1,
            V_sc_2,
            V_off_1,
            V_off_2,
            V_d_1,
            V_d_2
        ]
        V_sc = V_sc_1 + V_sc_2
        V_on = V_on_1 + V_on_2
        V_d = V_d_1 + V_d_2
        V_off = V_off_1 + V_off_2
        v = V_on + V_d + V_off + V_sc
push!(Vs,[V_on_1,V_on_2,V_sc_1,V_sc_2,V_off_1,V_off_2,V_d_1,V_d_2])
        if v == 0
            break
        end
        δt = randexp(1)[1]/(sum(Rates))
        i = sample(1:length(Reactions!), Weights(Rates))
        if i in [1,4]
            n1 += 1
        elseif i in [3,5]
            n1 -= 1
        end
        if i in [2,3]
            n2 += 1
        elseif i in [4,6]
            n2 -= 1
        end
        #### update state and recording ####
        Reactions![i](state)
        push!(n1s,n1)
        push!(n2s,n2)
        protein_position_1 = find_protein_position_1(ℓ₁,state)
        protein_position_2 = find_protein_position_2(ℓ₂,state)
        push!(p1s,protein_position_1)
        push!(p2s,protein_position_2)
        if n1 ≠ length(protein_position_1)
            @error "n1 ≠ length(protein_position_1)"
        end
        if n2 ≠ length(protein_position_2)
            @error "n2 ≠ length(protein_position_2)"
        end
        Δt = Δt + δt
        print("$(Δt) \r")
        t = t + δt
        push!(Time,t)
        push!(Length,sum([abs(i) for i in state])/(L))
        push!(state_1,sum([1 for i in state if i==1])/L)
        push!(state_2,sum([1 for i in state if i==-1])/L)
    end
end
