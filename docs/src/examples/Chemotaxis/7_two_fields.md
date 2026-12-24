```@meta
EditURL = "../../../../examples/Chemotaxis/7_two_fields.jl"
```

# Two opposing chemical fields

Microbes can respond to several chemicals at once. Each chemical is a model
property holding a `ChemicalField`, with a name of our choice.
A behavior senses the field named by its `field` keyword
(`:chemicalfield` if unspecified), so a microbe that
is attracted to one substance and repelled by another carries one behavior
per substance, each with its own parameters.

Here the attractant increases with `x` while the repellent decreases with `x`,
so that both gradients push towards positive `x`.
We compare a population sensing only the attractant with one sensing both.

````@example 7_two_fields
using MicrobeAgents
using DataFrames
using Plots
using Random

L = 6000.0 # μm
space = ContinuousSpace((L, L); periodic = false)
attractant = ChemicalField{2}(;
    concentration_field = (m, model) -> position(m)[1] / L * 10,
    concentration_gradient = (m, model) -> SVector(10 / L, 0.0),
)
repellent = ChemicalField{2}(;
    concentration_field = (m, model) -> (L - position(m)[1]) / L * 10,
    concentration_gradient = (m, model) -> SVector(-10 / L, 0.0),
)
dt = 0.1 # s
model = StandardABM(Microbe{2}, space, dt;
    properties = Dict(:attractant => attractant, :repellent => repellent),
    rng = Xoshiro(42),
)
````

The attractant-only population carries one `Celani`; the other carries a second
one tied to the `:repellent` field, with a negative `gain`.
Biases multiply across behaviors, so the two signals combine.

````@example 7_two_fields
motility = RunTumble([30.0], 1.0, Isotropic(2))
attract = Celani(field=:attractant, chemotactic_precision=50, gain=20)
repel = Celani(field=:repellent, chemotactic_precision=50, gain=-20)
center = SVector(L/2, L/2)
radius = 0.5
rotational_diffusivity = 0.05
for _ in 1:100
    add_agent!(center, model; radius, rotational_diffusivity, motility, behaviors=(attract,))
    add_agent!(center, model; radius, rotational_diffusivity, motility, behaviors=(attract, repel))
end
````

Agents are added alternately, so odd ids belong to the attractant-only population
and even ids to the other one.
We run the simulation and plot the last 15 s of each trajectory.

````@example 7_two_fields
nsteps = 3000 # 300 s
adf, = run!(model, nsteps; adata=[position])
transform!(adf, :position => ByRow(identity) => [:x, :y])
gdf = groupby(adf, :id)

plot(xlabel="x (μm)", ylabel="y (μm)")
xlims!(0, L)
ylims!(0, L)
for g in gdf
    color = isodd(first(g.id)) ? 1 : 2
    plot!(g.x[end-150:end], g.y[end-150:end]; color, lab=false)
    scatter!([g.x[end]], [g.y[end]]; color, msw=0, lab=false)
end
plot!()
````

Both populations climb the attractant gradient,
but the second one (in orange) is also
pushed away from the repellent, so it drifts faster.

