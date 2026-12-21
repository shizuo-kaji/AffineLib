using Test
using LinearAlgebra
using AffineLib

# Minimal zero-dependency JSON parser so `Pkg.test()` needs only stdlib Test & LinearAlgebra.
struct _JsonParser
    s::String
    i::Base.RefValue{Int}
end

function _skip_ws(p::_JsonParser)
    n = ncodeunits(p.s)
    while p.i[] <= n
        c = codeunit(p.s, p.i[])
        (c == 0x20 || c == 0x09 || c == 0x0a || c == 0x0d) || break
        p.i[] += 1
    end
end

function _parse_str(p::_JsonParser)
    _skip_ws(p)
    p.i[] += 1 # '"'
    buf = IOBuffer()
    while p.i[] <= ncodeunits(p.s)
        c = p.s[p.i[]]
        p.i[] = nextind(p.s, p.i[])
        if c == '"'
            return String(take!(buf))
        elseif c == '\\'
            esc = p.s[p.i[]]
            p.i[] = nextind(p.s, p.i[])
            write(buf, esc == 'n' ? '\n' : esc == 't' ? '\t' : esc)
        else
            write(buf, c)
        end
    end
    error("Unterminated JSON string")
end

function _parse_val(p::_JsonParser)
    _skip_ws(p)
    c = p.s[p.i[]]
    if c == '{'
        p.i[] += 1
        d = Dict{String,Any}()
        _skip_ws(p)
        if p.s[p.i[]] == '}'
            p.i[] += 1
            return d
        end
        while true
            k = _parse_str(p)
            _skip_ws(p)
            p.i[] += 1 # ':'
            d[k] = _parse_val(p)
            _skip_ws(p)
            sep = p.s[p.i[]]
            p.i[] += 1
            sep == '}' && break
        end
        return d
    elseif c == '['
        p.i[] += 1
        arr = Any[]
        _skip_ws(p)
        if p.s[p.i[]] == ']'
            p.i[] += 1
            return arr
        end
        while true
            push!(arr, _parse_val(p))
            _skip_ws(p)
            sep = p.s[p.i[]]
            p.i[] += 1
            sep == ']' && break
        end
        return arr
    elseif c == '"'
        return _parse_str(p)
    elseif startswith(SubString(p.s, p.i[]), "true")
        p.i[] += 4
        return true
    elseif startswith(SubString(p.s, p.i[]), "false")
        p.i[] += 5
        return false
    elseif startswith(SubString(p.s, p.i[]), "null")
        p.i[] += 4
        return nothing
    else
        start = p.i[]
        n = ncodeunits(p.s)
        while p.i[] <= n
            b = codeunit(p.s, p.i[])
            ((b >= 0x30 && b <= 0x39) || b == 0x2d || b == 0x2b || b == 0x2e || b == 0x65 || b == 0x45) || break
            p.i[] += 1
        end
        return parse(Float64, SubString(p.s, start, p.i[] - 1))
    end
end

_to_mat(x) = Matrix{Float64}(reduce(vcat, (Float64.(row)' for row in x)))
_to_vec(x) = Float64.(x)

golden_path = joinpath(@__DIR__, "..", "..", "tests", "golden_vectors.json")
golden = _parse_val(_JsonParser(read(golden_path, String), Ref(1)))

@testset "AffineLib.jl Golden Vectors" begin
    @testset "SO(3)" begin
        for tc in golden["so3_cases"]
            w = _to_vec(tc["omega"])
            R = _to_mat(tc["R"])
            @test isapprox(exp_so(hat_so(w)), R; atol=1e-11)
            @test isapprox(exp_so(log_so(R)), R; atol=1e-11)
            if norm(w) < pi - 1e-3
                @test isapprox(log_so(R), _to_mat(tc["logR_principal"]); atol=1e-11)
            end
        end
        for tc in golden["soc_cases"]
            R = _to_mat(tc["R"])
            P = _to_mat(tc["P"])
            @test isapprox(log_soc(R, P), _to_mat(tc["logR"]); atol=1e-11)
        end
    end

    @testset "SE(3)" begin
        for tc in golden["se3_cases"]
            xi = _to_mat(tc["xi_col"])
            SE = _to_mat(tc["SE_col"])
            P = _to_mat(tc["P_col"])
            @test isapprox(exp_se(xi; convention=:col), SE; atol=1e-11)
            @test isapprox(log_sec(SE, P; convention=:col), xi; atol=1e-10)
            @test isapprox(exp_se(transpose(xi); convention=:row), transpose(SE); atol=1e-11)
            log_row = log_sec(transpose(SE), transpose(P); convention=:row)
            @test isapprox(exp_se(log_row; convention=:row), transpose(SE); atol=1e-11)
            @test isapprox(log_row, transpose(xi); atol=1e-10)
        end
    end

    @testset "Sym(3) & Sym+(3)" begin
        for tc in golden["sym_cases"]
            L = _to_mat(tc["logS"])
            S = _to_mat(tc["S"])
            @test isapprox(exp_sym(L), S; atol=1e-10)
            @test isapprox(log_sym(S), L; atol=1e-10)
        end
    end

    @testset "Aff+(3) & Blending" begin
        for tc in golden["aff_cases"]
            M = _to_mat(tc["M_col"])
            for mode in (:sse, :srl)
                exp_v = _to_vec(tc["vec12_$(mode)_col"])
                v = parametrise_aff(M; mode=mode, convention=:col)
                @test isapprox(v, exp_v; atol=1e-10)
                @test isapprox(unparametrise_aff(v; mode=mode, convention=:col), M; atol=1e-10)
            end
        end
        for tc in golden["frechet_so_cases"]
            Rs = [_to_mat(m) for m in tc["matrices"]]
            w = _to_vec(tc["weights"])
            @test isapprox(frechet_so(Rs, w; max_step=30), _to_mat(tc["mean"]); atol=1e-10)
        end
        for tc in golden["frechet_sym_cases"]
            Ss = [_to_mat(m) for m in tc["matrices"]]
            w = _to_vec(tc["weights"])
            @test isapprox(frechet_sym(Ss, w; max_step=30), _to_mat(tc["mean"]); atol=1e-10)
        end
        for tc in golden["blend_cases"]
            Ms_col = [_to_mat(m) for m in tc["M_col"]]
            Ms_row = [Matrix(transpose(M)) for M in Ms_col]
            w = _to_vec(tc["weights"])
            mode = Symbol(tc["mode"])
            @test isapprox(blend_aff(Ms_col, w; mode=mode, convention=:col), _to_mat(tc["result_col"]); atol=1e-10)
            @test isapprox(blend_aff(Ms_row, w; mode=mode, convention=:row), _to_mat(tc["result_row"]); atol=1e-10)
        end
        for tc in golden["quat_cases"]
            qs = [_to_vec(q) for q in tc["quats_xyzw"]]
            w = _to_vec(tc["weights"])
            got = blend_quat(qs, w)
            expected = _to_vec(tc["result_xyzw"])
            dot(got, expected) < 0 && (got = -got)
            @test isapprox(got, expected; atol=1e-11)
        end
    end

    @testset "Generic Real (BigFloat & Jacobi fallback)" begin
        L = BigFloat[0.2 0.1 0.0; 0.1 -0.3 0.05; 0.0 0.05 0.4]
        S = exp_sym(L)
        @test eltype(S) == BigFloat
        @test isapprox(log_sym(S), L; atol=BigFloat("1e-60"))

        # F14: tiny scale matrix in BigFloat
        At = BigFloat("1e-100") .* BigFloat[2 1 0; 1 2 0; 0 0 2]
        @test isapprox(exp_sym(log_sym(At)), At; rtol=BigFloat("1e-60"))

        # F15: wrong dimensions throw DimensionMismatch
        @test_throws DimensionMismatch exp_sym(zeros(BigFloat, 2, 2))
    end
end
