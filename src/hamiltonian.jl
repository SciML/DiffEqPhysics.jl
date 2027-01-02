const TOO_MANY_ARGUMENTS_ERROR_MESSAGE = """
All methods for the model function `H` had too many arguments. A
Hamiltonian `H` must define either `H(p, q, param)` or `H(p, q, param, t)`. This error
can be thrown if you define an Hamiltonian for example as `H(p, q, param1, param2, t)`.
For more information on the required number of arguments for the function
you were defining, consult the documentation for the `HamiltonianProblem`.
"""

struct HamiltonianTooManyArgumentsError <: Exception
    fname::String
    f::Any
end

function Base.showerror(io::IO, e::HamiltonianTooManyArgumentsError)
    println(io, TOO_MANY_ARGUMENTS_ERROR_MESSAGE)
    print(io, "Offending function: ")
    printstyled(io, e.fname; bold = true, color = :red)
    println(io, "\nMethods:")
    return println(io, methods(e.f))
end

const TOO_FEW_ARGUMENTS_ERROR_MESSAGE = """
All methods for the Hamiltonian `H` had too few arguments. A
Hamiltonian `H` must define either `H(p, q, param)` or `H(p, q, param, t)`. This error
can be thrown if you define an Hamiltonian for example as `H(p, q)`.
Note that `param` must be in the arguments list even if it's not used.
For more information on the required number of arguments for the function
you were defining, consult the documentation for the `HamiltonianProblem`.
"""

struct HamiltonianTooFewArgumentsError <: Exception
    fname::String
    f::Any
end

function Base.showerror(io::IO, e::HamiltonianTooFewArgumentsError)
    println(io, TOO_FEW_ARGUMENTS_ERROR_MESSAGE)
    print(io, "Offending function: ")
    printstyled(io, e.fname; bold = true, color = :red)
    println(io, "\nMethods:")
    return println(io, methods(e.f))
end

const ARGUMENTS_ERROR_MESSAGE = """
Methods dispatches for the Hamiltonian `H` do not match the required number.
A Hamiltonian `H` must define either `H(p, q, param)` or `H(p, q, param, t)`. This error
can be thrown if you define an Hamiltonian for example as `H(p)`.
Note that arguments must be in the arguments list even if it's not used.
For more information on the required number of arguments for the function
you were defining, consult the documentation for the `HamiltonianProblem`.
"""

struct HamiltonianFunctionArgumentsError <: Exception
    fname::String
    f::Any
end

function Base.showerror(io::IO, e::HamiltonianFunctionArgumentsError)
    println(io, ARGUMENTS_ERROR_MESSAGE)
    print(io, "Offending function: ")
    printstyled(io, e.fname; bold = true, color = :red)
    println(io, "\nMethods:")
    return println(io, methods(e.f))
end

struct HamiltonianProblem{iip} <: AbstractDynamicalODEProblem end

"""
    HamiltonianProblem(H, p0, q0, tspan, param=nothing; kwargs...)
    HamiltonianProblem((dp, dq), p0, q0, tspan, param=nothing; kwargs...)

Define a Hamiltonian system as a SciML dynamical ODE problem.

The Hamiltonian form evolves canonical momenta `p` and coordinates `q` according to

```math
\\dot{q} = \\partial H / \\partial p, \\qquad
\\dot{p} = -\\partial H / \\partial q.
```

# Arguments

- `H`: Hamiltonian function. It should support `H(p, q, param, t)`. The deprecated
  three-argument form `H(p, q, param)` is still accepted.
- `(dp, dq)`: Pair of derivative functions, where `dp` computes `-∂H/∂q` and `dq`
  computes `∂H/∂p`. This form skips automatic differentiation.
- `p0`: Initial canonical momentum. Scalars, static arrays, and other
  `AbstractArray`s are supported.
- `q0`: Initial canonical coordinate with a shape compatible with `p0`.
- `tspan`: Time span passed to the generated `ODEProblem`.
- `param`: Parameter object passed through to `H`, `dp`, and `dq`. If omitted,
  `NullParameters()` is used.

# Keyword Arguments

- `kwargs...`: Additional keyword arguments forwarded to the generated `ODEProblem`.

# Returns

- An `ODEProblem` containing a `DynamicalODEFunction`.

# Interface

- Scalar and static-array states use out-of-place derivative functions with
  signatures `dp(p, q, param, t)` and `dq(p, q, param, t)`.
- Mutable `AbstractArray` states use in-place derivative functions with signatures
  `dp!(dp, p, q, param, t)` and `dq!(dq, p, q, param, t)`.
- The automatic-differentiation constructor differentiates `H` with ForwardDiff.jl.

!!! note
    Prefer `H(p, q, param, t)` for new code. `H(p, q, param)` is deprecated and
    supported only for backward compatibility.

# Examples

```julia
using DiffEqPhysics

H(p, q, params, t) = p^2 / 2 + params.k * q^2 / 2
prob = HamiltonianProblem(H, 1.0, 0.0, (0.0, 10.0), (; k = 2.0))
```
"""
function HamiltonianProblem(
        H, p0::S, q0::T, tspan, param = NullParameters(); kwargs...
    ) where {S, T}
    iip = T <: AbstractArray && !(T <: StaticArraysCore.SArray) && S <: AbstractArray &&
        !(S <: StaticArraysCore.SArray)
    return HamiltonianProblem{iip}(H, p0, q0, tspan, param; kwargs...)
end

const FORWARDDIFF_BACKEND = AutoForwardDiff()

function generic_derivative(q0, hami, x)
    return gradient(hami, FORWARDDIFF_BACKEND, x)
end

function generic_derivative(q0::Number, hami, x)
    return derivative(hami, FORWARDDIFF_BACKEND, x)
end

function HamiltonianProblem{false}(
        (dp, dq)::Tuple{Any, Any}, p0, q0, tspan, param = NullParameters(); kwargs...
    )
    return ODEProblem(
        DynamicalODEFunction{false}(dp, dq),
        ArrayPartition(p0, q0), tspan, param; kwargs...
    )
end
function HamiltonianProblem{true}(
        (dp, dq)::Tuple{Any, Any}, p0, q0, tspan, param = NullParameters(); kwargs...
    )
    return ODEProblem(
        DynamicalODEFunction{true}(dp, dq), ArrayPartition(p0, q0), tspan, param; kwargs...
    )
end

function HamiltonianProblem{false}(H, p0, q0, tspan, param = NullParameters(); kwargs...)
    try
        isinplace(H, 4)
    catch e
        if e isa TooManyArgumentsError
            throw(HamiltonianTooManyArgumentsError(e.fname, e.f))
        elseif e isa TooFewArgumentsError
            throw(HamiltonianTooFewArgumentsError(e.fname, e.f))
        elseif e isa FunctionArgumentsError
            throw(HamiltonianFunctionArgumentsError(e.fname, e.f))
        end
    end

    if 4 in numargs(H)
        dp = (p, q, param, t) -> generic_derivative(q0, q -> -H(p, q, param, t), q)
        dq = (p, q, param, t) -> generic_derivative(q0, p -> H(p, q, param, t), p)
    else
        issue_depwarn()
        dp = (p, q, param, t) -> generic_derivative(q0, q -> -H(p, q, param), q)
        dq = (p, q, param, t) -> generic_derivative(q0, p -> H(p, q, param), p)
    end
    return HamiltonianProblem{false}((dp, dq), p0, q0, tspan, param; kwargs...)
end

const PRIMITIVE_DUAL_FREE_TYPES = Union{
    Float16, Float32, Float64,
    Int8, Int16, Int32, Int64, Int128,
    UInt8, UInt16, UInt32, UInt64, UInt128,
    Bool, Char, Nothing, Missing, Symbol, String, NullParameters,
}

# Only prepare gradients when the bound callable's type cannot hide a ForwardDiff Dual
# behind an abstract container or field (e.g. `Dict{Symbol,Real}`, `Vector{Any}`, `Ref{Any}`).
function is_dual_free_type(
        @nospecialize(T::Type),
        seen::IdDict{Any, Nothing} = IdDict{Any, Nothing}(),
    )
    isconcretetype(T) || return false
    haskey(seen, T) && return true
    T <: PRIMITIVE_DUAL_FREE_TYPES && return true
    T <: Array && return is_dual_free_type(eltype(T), seen)
    T <: Dict &&
        return is_dual_free_type(keytype(T), seen) && is_dual_free_type(valtype(T), seen)
    if T <: Real || T <: Ptr || T <: Type || T <: Module ||
            (fieldcount(T) == 0 && !Base.issingletontype(T))
        return false
    end
    seen[T] = nothing
    for F in fieldtypes(T)
        is_dual_free_type(F, seen) || return false
    end
    return true
end

@generated function dual_free_val(::Type{T}) where {T}
    return is_dual_free_type(T) ? Val{true}() : Val{false}()
end

function prepare_hamiltonian_gradient(
        ::Val{true}, initial_energy, x, bind_energy, backend, time
    )
    x_type, energy_type, shape = typeof(x), typeof(initial_energy), size(x)
    prep = prepare_gradient(initial_energy, backend, x)
    lock = Threads.SpinLock()
    return function (out, y, other, param, t)
        energy = bind_energy(other, param, time(t))
        if typeof(y) === x_type && size(y) == shape &&
                typeof(energy) === energy_type && trylock(lock)
            try
                return gradient!(energy, out, prep, backend, y)
            finally
                unlock(lock)
            end
        end
        return gradient!(energy, out, backend, y)
    end
end

function prepare_hamiltonian_gradient(
        ::Val{false}, initial_energy, x, bind_energy, backend, time
    )
    return (out, y, other, param, t) ->
    gradient!(bind_energy(other, param, time(t)), out, backend, y)
end

function hamiltonian_gradient(f::F, x, other, param, t0, time::T) where {F, T}
    backend = FORWARDDIFF_BACKEND
    # ForwardDiff's tag must distinguish the types of the passive inputs.
    bind_energy(other, param, t) = y -> f(y, other, param, t)
    if t0 !== nothing && x isa Array{<:AbstractFloat} && isconcretetype(eltype(x)) && !isempty(x)
        initial_energy = bind_energy(other, param, something(t0))
        # Dispatch via `Val` so Julia does not infer `prepare_gradient` (which triggers
        # ForwardDiff's `@generated tagcount`) for abstract or opaque passive contexts.
        return prepare_hamiltonian_gradient(
            dual_free_val(typeof(initial_energy)), initial_energy, x, bind_energy, backend, time
        )
    end
    return (out, y, other, param, t) ->
    gradient!(bind_energy(other, param, time(t)), out, backend, y)
end

function HamiltonianProblem{true}(H, p0, q0, tspan, param = NullParameters(); kwargs...)
    try
        isinplace(H, 4)
    catch e
        if e isa TooManyArgumentsError
            throw(HamiltonianTooManyArgumentsError(e.fname, e.f))
        elseif e isa TooFewArgumentsError
            throw(HamiltonianTooFewArgumentsError(e.fname, e.f))
        elseif e isa FunctionArgumentsError
            throw(HamiltonianFunctionArgumentsError(e.fname, e.f))
        end
    end
    energy, t0, time = if 4 in numargs(H)
        start = tspan isa Tuple{Any, Any} ? first(tspan) : nothing
        H, start === nothing ? nothing : Some(start), identity
    else
        issue_depwarn()
        (p, q, param, _) -> H(p, q, param), Some(nothing), Returns(nothing)
    end
    qgradient = hamiltonian_gradient((q, p, param, t) -> -energy(p, q, param, t), q0, p0, param, t0, time)
    dp = (out, p, q, param, t) -> qgradient(out, q, p, param, t)
    dq = hamiltonian_gradient((p, q, param, t) -> energy(p, q, param, t), p0, q0, param, t0, time)
    return HamiltonianProblem{true}((dp, dq), p0, q0, tspan, param; kwargs...)
end

function issue_depwarn()
    return Base.depwarn(
        "Hamiltonians with 3 arguments are deprecated; please use `H(p, q, params, t)`",
        :HamiltonianProblem
    )
end
