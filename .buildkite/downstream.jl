using Pkg

package, mode = ARGS
checkout = dirname(@__DIR__)
Pkg.activate(; temp=true)
Pkg.develop(path=checkout)
if mode == "dev"
    Pkg.develop(package; shared=false)
elseif mode == "release"
    Pkg.add(package)
else
    error("Unknown downstream mode: $mode")
end
downstream = Pkg.dependencies()[Pkg.project().dependencies[package]].source

# Resolve test dependencies up front. Otherwise Pkg.test can replace the
# checkout with a registry release when it re-resolves the test environment.
Pkg.activate(; temp=true)
write(Base.active_project(), read(joinpath(downstream, "test", "Project.toml")))
Pkg.develop([PackageSpec(path=checkout), PackageSpec(path=downstream)])
Pkg.build(package)
Pkg.test(package; allow_reresolve=false, julia_args=["-L", joinpath(@__DIR__, "check_checkout.jl")])
