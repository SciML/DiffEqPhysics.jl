prepared_energy(p, q, k, t) = (sum(abs2, p) + (k + t) * sum(abs2, q)) / 2
prepared_energy(p, q, k) = prepared_energy(p, q, k, zero(k))

function hamiltonian_rhs(prob, t)
    out = similar(prob.u0)
    prob.f(out, prob.u0, prob.p, t)
    return out
end

function rhs_allocations(f::F, out, p0, q0, k, t) where {F}
    f(out, p0, q0, k, t)
    return @allocated f(out, p0, q0, k, t)
end

@testset "Prepared mutable Hamiltonian derivatives" begin
    p0, q0 = [1.0, -2.0], [3.0, 4.0]
    tspan, k, t = (0.0, 1.0), 2.0, 0.5
    prob = HamiltonianProblem(prepared_energy, p0, q0, tspan, k)
    rhs = hamiltonian_rhs(prob, t)
    @test rhs.x == (-(k + t) .* q0, p0)
    @test rhs_allocations(prob.f.f1, rhs.x[1], p0, q0, k, t) == 0
    @test rhs_allocations(prob.f.f2, rhs.x[2], p0, q0, k, t) == 0

    for (p, q, param, time) in (
            ([1.0, 2.0, 3.0], [4.0, 5.0, 6.0], k, t),
            (Float32.(p0), Float32.(q0), Float32(k), Float32(t)),
            (p0, q0, 3.0, 0.75),
        )
        modified = remake(prob; u0 = ArrayPartition(p, q), p = param)
        @test hamiltonian_rhs(modified, time).x == (-(param + time) .* q, p)
    end

    jac = ForwardDiff.jacobian(vcat(p0, q0)) do state
        modified = remake(prob; u0 = ArrayPartition(state[1:2], state[3:4]))
        dp, dq = hamiltonian_rhs(modified, t).x
        return vcat(dp, dq)
    end
    @test jac == [0 0 -2.5 0; 0 0 0 -2.5; 1 0 0 0; 0 1 0 0]

    dp_dk = ForwardDiff.derivative(k) do param
        out = fill(zero(param), length(q0))
        prob.f.f1(out, p0, q0, param, t)
        return out[1]
    end
    @test dp_dk == -q0[1]

    legacy = HamiltonianProblem((p, q, param) -> prepared_energy(p, q, param), p0, q0, tspan, k)
    @test hamiltonian_rhs(legacy, t).x == (-k .* q0, p0)

    empty_prob = HamiltonianProblem(prepared_energy, Float64[], Float64[], tspan, k)
    @test isempty(empty_prob.u0)

    results = Vector{Bool}(undef, 64)
    Threads.@threads for i in eachindex(results)
        p, q = i .* p0, i .* q0
        u = ArrayPartition(p, q)
        out = similar(u)
        prob.f(out, u, k, t)
        results[i] = out.x == (-(k + t) .* q, p)
    end
    @test all(results)
end

legacy_parameter_energy(p, q, k) = (sum(abs2, p) + k * sum(abs2, q)) / 2
parameter_energy(p, q, k, t) = legacy_parameter_energy(p, q, k)
coupled_energy(p, q, k, t) = sum(p .* q)

function fresh_parameter_force(energy, k)
    prob = HamiltonianProblem(energy, [1.0, 2.0], [3.0, 4.0], (0.0, 1.0), k)
    out = ArrayPartition(zeros(typeof(k), 2), zeros(typeof(k), 2))
    prob.f(out, prob.u0, prob.p, 0.5)
    return out.x[1][1]
end

fresh_parameter_force(k) = fresh_parameter_force(parameter_energy, k)
fresh_legacy_force(k) = fresh_parameter_force(legacy_parameter_energy, k)

function fresh_time_force(t)
    prob = HamiltonianProblem(prepared_energy, [1.0], [2.0], (zero(t), one(t)), 2.0)
    out = ArrayPartition(zeros(typeof(t), 1), zeros(typeof(t), 1))
    prob.f(out, prob.u0, prob.p, t)
    return out.x[1][1]
end

function fresh_coupled_rhs(x, p, q)
    prob = HamiltonianProblem(coupled_energy, p, q, (0.0, 1.0))
    out = ArrayPartition(zeros(typeof(x), 1), zeros(typeof(x), 1))
    prob.f(out, prob.u0, prob.p, 0.5)
    return out
end

@testset "ForwardDiff through fresh mutable Hamiltonian problems" begin
    @test fresh_parameter_force(2.0) == -6.0
    @test ForwardDiff.derivative(fresh_parameter_force, 2.0) == -3.0

    @test fresh_time_force(0.5) == -5.0
    @test ForwardDiff.derivative(fresh_time_force, 0.5) == -2.0

    @test fresh_coupled_rhs(2.0, [2.0], [3.0]).x == ([-2.0], [3.0])
    @test ForwardDiff.derivative(p -> fresh_coupled_rhs(p, [p], [3.0]).x[1][1], 2.0) == -1.0
    @test ForwardDiff.derivative(q -> fresh_coupled_rhs(q, [2.0], [q]).x[2][1], 3.0) == 1.0

    @test fresh_legacy_force(2.0) == -6.0
    @test ForwardDiff.derivative(fresh_legacy_force, 2.0) == -3.0
end

@testset "Reentrant Hamiltonian RHS and exception recovery" begin
    p0, q0 = ones(17), fill(2.0, 17)
    k, t = 2.0, 0.5
    recurse = Ref{Union{Nothing, Function}}(nothing)
    fail = Ref(false)
    energy = function (p, q, param, time)
        fail[] && error("Hamiltonian failed")
        nested = recurse[]
        if nested !== nothing
            recurse[] = nothing
            try
                nested()
            finally
                recurse[] = nested
            end
        end
        return prepared_energy(p, q, param, time)
    end
    prob = HamiltonianProblem(energy, p0, q0, (0.0, 1.0), k)
    inner_p, inner_q = 3 .* p0, 4 .* q0
    inner_u = ArrayPartition(inner_p, inner_q)
    inner_out = similar(inner_u)
    recurse[] = () -> prob.f(inner_out, inner_u, k, t)
    @test hamiltonian_rhs(prob, t).x == (-(k + t) .* q0, p0)
    @test inner_out.x == (-(k + t) .* inner_q, inner_p)

    recurse[] = nothing
    fail[] = true
    @test_throws ErrorException hamiltonian_rhs(prob, t)
    fail[] = false
    @test hamiltonian_rhs(prob, t).x == (-(k + t) .* q0, p0)
end


dict_parameter_energy(p, q, param, t) = (sum(abs2, p) + param[:k] * sum(abs2, q)) / 2
indexed_parameter_energy(p, q, k, t) = (sum(abs2, p) + (k[1] + t) * sum(abs2, q)) / 2
remade_indexed_energy(p, q, k, t) = (sum(abs2, p) + (k[1] + t) * sum(abs2, q)) / 2
typed_then_any_energy(p, q, k, t) = (sum(abs2, p) + (k[1] + t) * sum(abs2, q)) / 2
ref_parameter_energy(p, q, k, t) = (sum(abs2, p) + (k[] + t) * sum(abs2, q)) / 2
named_parameter_energy(p, q, k, t) = (sum(abs2, p) + (k.k + t) * sum(abs2, q)) / 2

function fresh_dict_force(k)
    prob = HamiltonianProblem(dict_parameter_energy, [1.0], [2.0], (0.0, 1.0), Dict{Symbol, Real}(:k => k))
    out = ArrayPartition(zeros(typeof(k), 1), zeros(typeof(k), 1))
    prob.f(out, prob.u0, prob.p, 0.5)
    return out.x[1][1]
end

function existing_container_force(prob, param, x)
    out = ArrayPartition(zeros(typeof(x), 1), zeros(typeof(x), 1))
    prob.f(out, prob.u0, param, 0.5)
    return out.x[1][1]
end

function remade_any_force(prob, x)
    modified = remake(prob; p = Any[x])
    out = ArrayPartition(zeros(typeof(x), 1), zeros(typeof(x), 1))
    modified.f(out, modified.u0, modified.p, 0.5)
    return out.x[1][1]
end

function nested_dict_any_force(prob, x)
    return existing_container_force(prob, Dict{Any, Any}(:k => x), x)
end

function nested_vec_any_force(prob, x)
    return existing_container_force(prob, Any[x], x)
end

function nested_vec_real_force(prob, x)
    return existing_container_force(prob, Real[x], x)
end

function nested_ref_any_force(prob, x)
    return existing_container_force(prob, Ref{Any}(x), x)
end

function nested_named_any_force(prob, x)
    return existing_container_force(prob, NamedTuple{(:k,), Tuple{Any}}((x,)), x)
end

function typed_then_any_force(prob, x)
    return existing_container_force(prob, Any[x], x)
end

function closure_ref_any_force(prob, box, x)
    box[] = x
    out = ArrayPartition(zeros(typeof(x), 1), zeros(typeof(x), 1))
    prob.f(out, prob.u0, prob.p, 0.5)
    return out.x[1][1]
end

@testset "ForwardDiff through abstract passive contexts" begin
    # Constructor warmup alone must not register an inner ForwardDiff tag.
    HamiltonianProblem(dict_parameter_energy, [1.0], [2.0], (0.0, 1.0), Dict{Symbol, Real}(:k => 2.0))
    @test ForwardDiff.derivative(fresh_dict_force, 2.0) == -2.0

    any_prob = HamiltonianProblem(indexed_parameter_energy, [1.0], [2.0], (0.0, 1.0), Any[2.0])
    @test ForwardDiff.derivative(x -> nested_vec_any_force(any_prob, x), 2.0) == -2.0

    any_remake_prob = HamiltonianProblem(remade_indexed_energy, [1.0], [2.0], (0.0, 1.0), Any[2.0])
    @test ForwardDiff.derivative(x -> remade_any_force(any_remake_prob, x), 2.0) == -2.0

    real_prob = HamiltonianProblem(indexed_parameter_energy, [1.0], [2.0], (0.0, 1.0), Real[2.0])
    @test ForwardDiff.derivative(x -> nested_vec_real_force(real_prob, x), 2.0) == -2.0

    dict_any_prob = HamiltonianProblem(dict_parameter_energy, [1.0], [2.0], (0.0, 1.0), Dict{Any, Any}(:k => 2.0))
    @test ForwardDiff.derivative(x -> nested_dict_any_force(dict_any_prob, x), 2.0) == -2.0

    ref_prob = HamiltonianProblem(ref_parameter_energy, [1.0], [2.0], (0.0, 1.0), Ref{Any}(2.0))
    @test ForwardDiff.derivative(x -> nested_ref_any_force(ref_prob, x), 2.0) == -2.0

    nt_prob = HamiltonianProblem(named_parameter_energy, [1.0], [2.0], (0.0, 1.0), NamedTuple{(:k,), Tuple{Any}}((2.0,)))
    @test ForwardDiff.derivative(x -> nested_named_any_force(nt_prob, x), 2.0) == -2.0

    box = Ref{Any}(2.0)
    closure_energy = (p, q, k, t) -> (sum(abs2, p) + (box[] + t) * sum(abs2, q)) / 2
    closure_prob = HamiltonianProblem(closure_energy, [1.0], [2.0], (0.0, 1.0), 2.0)
    @test ForwardDiff.derivative(x -> closure_ref_any_force(closure_prob, box, x), 2.0) == -2.0

    # A warmed typed problem must fall back cleanly when later called with an Any container holding a dual.
    typed_prob = HamiltonianProblem(typed_then_any_energy, [1.0], [2.0], (0.0, 1.0), [2.0])
    hamiltonian_rhs(typed_prob, 0.5)
    @test ForwardDiff.derivative(x -> typed_then_any_force(typed_prob, x), 2.0) == -2.0

    # Concrete primal passive container (Dict{Symbol, Float64}) remains eligible for caching.
    typed_dict_prob = HamiltonianProblem(dict_parameter_energy, [1.0], [2.0], (0.0, 1.0), Dict(:k => 2.0))
    typed_out = similar(typed_dict_prob.u0)
    @test rhs_allocations(typed_dict_prob.f.f1, typed_out.x[1], typed_dict_prob.u0.x[1], typed_dict_prob.u0.x[2], typed_dict_prob.p, 0.5) == 0
    @test rhs_allocations(typed_dict_prob.f.f2, typed_out.x[2], typed_dict_prob.u0.x[1], typed_dict_prob.u0.x[2], typed_dict_prob.p, 0.5) == 0
end
