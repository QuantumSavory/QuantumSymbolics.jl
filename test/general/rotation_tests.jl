using Test
using QuantumSymbolics
using QuantumOptics
using Symbolics

@testset "Rotation" begin
    @testset "express tests" begin
        b = SpinBasis(1//2)

        @test isapprox(express(RotXGate(π/2)), Operator(b, [1 -im; -im 1]/√2))
        @test isapprox(express(RotYGate(π/2)), Operator(b, [1 -1; 1 1]/√2))
        @test isapprox(express(RotZGate(π/2)), Operator(b, [1-im 0; 0 1+im]/√2))
    end

    @testset "Identity tests" begin
        @test isequal(qsimplify(RotXGate(0), rewriter=qsimplify_rot), I)
        @test isequal(qsimplify(RotYGate(0), rewriter=qsimplify_rot), I)
        @test isequal(qsimplify(RotZGate(0), rewriter=qsimplify_rot), I)
    end

    @testset "Pauli tests" begin
        @test isequal(qsimplify(RotXGate(π), rewriter=qsimplify_rot), -im*X)
        @test isequal(qsimplify(RotYGate(π), rewriter=qsimplify_rot), -im*Y)
        @test isequal(qsimplify(RotZGate(π), rewriter=qsimplify_rot), -im*Z)

        @test isequal(qsimplify(RotXGate(1π), rewriter=qsimplify_rot), -im*X)
        @test isequal(qsimplify(RotYGate(1π), rewriter=qsimplify_rot), -im*Y)
        @test isequal(qsimplify(RotZGate(1π), rewriter=qsimplify_rot), -im*Z)
    end

    @testset "Fusion tests" begin 
        @test isequal(qsimplify(RotXGate(π/3) * RotXGate(π/3), rewriter=qsimplify_rot), RotXGate(2π/3))
        @test isequal(qsimplify(RotYGate(π/3) * RotYGate(π/3), rewriter=qsimplify_rot), RotYGate(2π/3))
        @test isequal(qsimplify(RotZGate(π/3) * RotZGate(π/3), rewriter=qsimplify_rot), RotZGate(2π/3))

        @test isequal(qsimplify(RotXGate(π/2) * RotXGate(-π/2), rewriter=qsimplify_rot), I)
        @test isequal(qsimplify(RotYGate(π/2) * RotYGate(-π/2), rewriter=qsimplify_rot), I)
        @test isequal(qsimplify(RotZGate(π/2) * RotZGate(-π/2), rewriter=qsimplify_rot), I)

        @test isequal(qsimplify(2 * RotXGate(π/2) * RotXGate(π/2), rewriter=qsimplify_rot), -2im*X)
        @test isequal(qsimplify(2 * RotYGate(π/2) * RotYGate(π/2), rewriter=qsimplify_rot), -2im*Y)
        @test isequal(qsimplify(2 * RotZGate(π/2) * RotZGate(π/2), rewriter=qsimplify_rot), -2im*Z)
    end

    @testset "Modulo tests" begin
        @test isequal(qsimplify(RotXGate(2π), rewriter=qsimplify_rot), -I)
        @test isequal(qsimplify(RotYGate(2π), rewriter=qsimplify_rot), -I)
        @test isequal(qsimplify(RotZGate(2π), rewriter=qsimplify_rot), -I)

        @test isequal(qsimplify(RotXGate(3π), rewriter=qsimplify_rot), im*X)
        @test isequal(qsimplify(RotYGate(3π), rewriter=qsimplify_rot), im*Y)
        @test isequal(qsimplify(RotZGate(3π), rewriter=qsimplify_rot), im*Z)

        @test isequal(qsimplify(RotXGate(4π), rewriter=qsimplify_rot), I)
        @test isequal(qsimplify(RotYGate(4π), rewriter=qsimplify_rot), I)
        @test isequal(qsimplify(RotZGate(4π), rewriter=qsimplify_rot), I)

        @test isequal(qsimplify(RotXGate(5π), rewriter=qsimplify_rot), -im*X)
        @test isequal(qsimplify(RotYGate(5π), rewriter=qsimplify_rot), -im*Y)
        @test isequal(qsimplify(RotZGate(5π), rewriter=qsimplify_rot), -im*Z)

        @test isequal(qsimplify(RotXGate(π) * RotXGate(π), rewriter=qsimplify_rot), -I)
        @test isequal(qsimplify(RotYGate(π) * RotYGate(π), rewriter=qsimplify_rot), -I)
        @test isequal(qsimplify(RotZGate(π) * RotZGate(π), rewriter=qsimplify_rot), -I)

        @test isequal(qsimplify(2 * RotXGate(3π/2) * RotXGate(2π/2), rewriter=qsimplify_rot), -2RotXGate(π/2))
        @test isequal(qsimplify(2 * RotYGate(3π/2) * RotYGate(2π/2), rewriter=qsimplify_rot), -2RotYGate(π/2))
        @test isequal(qsimplify(2 * RotZGate(3π/2) * RotZGate(2π/2), rewriter=qsimplify_rot), -2RotZGate(π/2))
    end

    @testset "Negative angle tests" begin
        for (R, P) in ((RotXGate, X), (RotYGate, Y), (RotZGate, Z))
            @test isequal(qsimplify(R(-π/2), rewriter=qsimplify_rot), R(-π/2))
            @test isequal(qsimplify(R(-π), rewriter=qsimplify_rot), im*P)
            @test isequal(qsimplify(R(-2π), rewriter=qsimplify_rot), -I)
            @test isequal(qsimplify(R(-3π), rewriter=qsimplify_rot), -im*P)
            @test isequal(qsimplify(R(-4π), rewriter=qsimplify_rot), I)
            @test isequal(qsimplify(R(-5π), rewriter=qsimplify_rot), im*P)
            @test isequal(qsimplify(R(-5π/2), rewriter=qsimplify_rot), -R(-π/2))
        end
    end

    @testset "Exponential tests" begin
        @test isequal(qsimplify(exp(-im * π/2 * X), rewriter=qsimplify_rot), -im*X)
        @test isequal(qsimplify(exp(-im * π/2 * Y), rewriter=qsimplify_rot), -im*Y)
        @test isequal(qsimplify(exp(-im * π/2 * Z), rewriter=qsimplify_rot), -im*Z)

        @test isequal(qsimplify(2 * exp(-im * 2π/2 * X) * exp(-im * 5π/2 * X), rewriter=qsimplify_rot), 2im*X)
        @test isequal(qsimplify(2 * exp(-im * 2π/2 * Y) * exp(-im * 5π/2 * Y), rewriter=qsimplify_rot), 2im*Y)
        @test isequal(qsimplify(2 * exp(-im * 2π/2 * Z) * exp(-im * 5π/2 * Z), rewriter=qsimplify_rot), 2im*Z)
    end

    @testset "Simplification consistency with express" begin
        for (R, P) in ((RotXGate, X), (RotYGate, Y), (RotZGate, Z))
            exprs = [
                # zero, ±π and angle reduction
                R(0), R(π), R(-π), R(2π), R(-2π), R(3π), R(-3π), R(4π), R(5π/2), R(-7π/2), R(13π/3), R(-41π/6),
                # fusion
                R(π/3)*R(π/5), R(π/2)*R(-π/2), 2*R(π/2)*R(π/2), R(3π/2)*R(π), R(-π/4)*R(-7π/4),
                # exponentials of Paulis
                exp(-im*π/8*P), exp(im*π/3*P), exp(-im*5π/2*P), 2*exp(-im*π*P)*exp(-im*5π/2*P),
            ]
            for e in exprs
                @test isapprox(express(qsimplify(e, rewriter=qsimplify_rot)), express(e); atol=1e-6)
            end
        end
    end

    @testset "Dagger tests" begin
        @variables θ
        for R in (RotXGate, RotYGate, RotZGate)
            for a in (π/3, -3π/4, 5π/2)
                @test isequal(dagger(R(a)), R(-a))
                @test isapprox(express(dagger(R(a))), dagger(express(R(a))))
            end
            @test isequal(dagger(R(θ)), R(-θ))
            @test isequal(dagger(dagger(R(θ))), R(θ))
            # a rotation times its adjoint simplifies to the identity
            @test isequal(qsimplify(R(θ) * dagger(R(θ)), rewriter=qsimplify_rot), I)
        end
    end

    @testset "Commutator tests" begin
        rots = (RotXGate(π/3), RotYGate(2π/5), RotZGate(-π/7), RotXGate(-3π/4), RotYGate(-5π/6), RotZGate(3π/8))
        for A in rots, B in (rots..., X, Y, Z)
            A === B && continue
            for (L, R) in ((A, B), (B, A))
                s = qsimplify(commutator(L, R), rewriter=qsimplify_commutator)
                expected = express(L)*express(R) - express(R)*express(L)
                if iszero(s)
                    @test isapprox(expected.data, zero(expected.data); atol=1e-12)
                else
                    @test isapprox(express(s), expected; atol=1e-12)
                end
            end
        end
    end

    @testset "Anticommutator tests" begin
        rots = (RotXGate(π/3), RotYGate(2π/5), RotZGate(-π/7), RotXGate(-3π/4), RotYGate(-5π/6), RotZGate(3π/8))
        for A in rots, B in (rots..., X, Y, Z)
            # anticommutators of rotations about different axes are deliberately left unsimplified
            B isa QuantumSymbolics.AbstractRotGate && typeof(A) != typeof(B) && continue
            for (L, R) in ((A, B), (B, A))
                s = qsimplify(anticommutator(L, R), rewriter=qsimplify_anticommutator)
                @test isapprox(express(s), express(L)*express(R) + express(R)*express(L); atol=1e-12)
            end
        end
    end

    @testset "Symbolic angle tests" begin
        @variables θ ϕ

        for R in (RotXGate, RotYGate, RotZGate)
            @test isequal(qsimplify(R(θ), rewriter=qsimplify_rot), R(θ))
            @test isequal(qsimplify(R(θ) * R(ϕ), rewriter=qsimplify_rot), R(θ + ϕ))
        end

        @test isequal(qsimplify(exp(-im * θ/2 * X), rewriter=qsimplify_rot), RotXGate(θ))
        @test isequal(qsimplify(exp(-im * θ/2 * Y), rewriter=qsimplify_rot), RotYGate(θ))
        @test isequal(qsimplify(exp(-im * θ/2 * Z), rewriter=qsimplify_rot), RotZGate(θ))

        @test iszero(qsimplify(commutator(RotXGate(θ), X)))
        @test iszero(qsimplify(commutator(RotXGate(θ), RotXGate(ϕ))))
        @test isequal(qsimplify(commutator(RotXGate(θ), Y)), 2*sin(θ/2)*Z)
        @test isequal(qsimplify(commutator(RotXGate(θ), RotYGate(ϕ))), -2im*sin(θ/2)*sin(ϕ/2)*Z)
        @test isequal(qsimplify(anticommutator(RotXGate(θ), Y)), 2*cos(θ/2)*Y)
        @test isequal(qsimplify(anticommutator(RotXGate(θ), RotXGate(ϕ))), 2*RotXGate(θ + ϕ))

        @test isequal(qsimplify(commutator(RotXGate(θ), Y), rewriter=qsimplify_rot), 2*sin(θ/2)*Z)
        @test isequal(qsimplify(anticommutator(RotXGate(θ), Y), rewriter=qsimplify_rot), 2*cos(θ/2)*Y)
    end
end
