### A Pluto.jl notebook ###
# v1.0.1

using Markdown
using InteractiveUtils

# This Pluto notebook uses @bind for interactivity. When running this notebook outside of Pluto, the following 'mock version' of @bind gives bound variables a default value (instead of an error).
macro bind(def, element)
    #! format: off
    return quote
        local iv = try Base.loaded_modules[Base.PkgId(Base.UUID("6e696c72-6542-2067-7265-42206c756150"), "AbstractPlutoDingetjes")].Bonds.initial_value catch; b -> missing; end
        local el = $(esc(element))
        global $(esc(def)) = Core.applicable(Base.get, el) ? Base.get(el) : iv(el)
        el
    end
    #! format: on
end

# ╔═╡ 099e3725-7bd5-4b09-a111-67fa7f8038d2
begin
	using Pkg; Pkg.activate("."); Pkg.instantiate()
	using DifferentialEquations
	using PlutoUI
	using Plots
	using LinearAlgebra
end

# ╔═╡ 5bca4fa1-c2df-40e9-95f7-8a9f8a077d65
#Planteamiento del sistema de ecuaciones diferenciales

function Richardson!(du, u, p, t)
	x, y = u
	du .= p*[x, y, 1]
end

# ╔═╡ c1b49efe-f5a8-4770-8b36-7f1780921e56
@bind max_time Slider(1:100, show_value=true)

# ╔═╡ 0727fbfa-9c0e-4b53-b914-02e47673a80d
#Varias condiciones iniciales:
begin
	CIs = [
		[0,1],
		[2.5, 0.2],
		[0.2, 2.5],
		[2.5, 2.5]
	]
	colores = [:green, :blue, :coral, :orange]
	etiquetas = ["CI: (0.1, 0.1)", "CI: (2.5, 0.2)", "CI: (0.2, 2.5)", "CI: (2.5, 2.5)"]
end

# ╔═╡ 4a064a67-14fb-4c26-9194-5dc0bc8e7518
#@bind m Clock(0.1, true)
@bind m Slider(1:500, show_value=true)

# ╔═╡ 9fe5d4ec-f186-4ebb-a648-0fe4a9d80508
#Definir parámetros y punto inicial
begin 
	u_0 = [2.5, 0.2]
	span = (0, max_time)
	p = [-mod(m, 500)/600 0.3 0.5; 0.2 -0.6 0.4]
end

# ╔═╡ 322b02bc-b14c-47f4-9993-fd41739e3dec
problema = ODEProblem(Richardson!, u_0, span, p)

# ╔═╡ 29a9a12e-9ad5-4cb5-bb98-1971b4fde9c3
begin
	sol = solve(problema)
	plot(sol)
end

# ╔═╡ f78eb875-a7ee-4aea-a58a-e763cd5da7c3
det(p[1:2,1:2])

# ╔═╡ dddbcd5b-28e4-411d-a011-485b3baa9ffa
tr(p[1:2,1:2])

# ╔═╡ 4a29c687-339d-4c1a-8eeb-fa1b212f1350
begin
	pl = plot()
	solutions = []
	for i in 1:length(CIs)
		push!(solutions, solve(ODEProblem(Richardson!, CIs[i], span, p)))
		plot!(pl, solutions[i], color=colores[i], label = etiquetas[i])
	end
end

# ╔═╡ f5307e9d-6e63-4286-8b8a-bc04b6c3d699
pl

# ╔═╡ 20be0435-313f-43db-94a5-a94f05c0b211
#Plano de fase
begin
	n = 20
	x_sup_lim= 7
	x_range = range(0, x_sup_lim, n)
	y_range = range(0, 3, n)
	
	p_fase = plot(
		x_lims = (0,x_sup_lim), y_lims = (0,3),
		title = "Plano de fase",
		x_label = "x(t)",
		y_label = "y(t)",
		size=(750, 500)
	)

	for x in x_range, y in y_range
		du = zeros(2)
		Richardson!(du, [x, y], p, 0)
		mag = norm(du)/0.1

		quiver!(p_fase, [x], [y], quiver=([du[1]/mag], [du[2]/mag]), color="gray")
	end

	#Nullclinas
	y_null= @. (-p[1,1]*x_range-p[1,3])/p[1,2]
	plot!(p_fase, x_range, y_null, label = "Nullclina x", lw=2, ls=:dot, color = "black")
	y_null_2 = @. -(p[2,1]*x_range + p[2,3])/p[2,2]
	plot!(p_fase, x_range, y_null_2, label = "Nullclina y", lw=2, ls=:dash, color = "black")

	#Trayectorias
	for i in 1:length(CIs)
	plot!(p_fase, solutions[i], idxs = (1,2), lw=2, label = etiquetas[i])
	end
end

# ╔═╡ 68c25c44-3376-41ef-b3fb-1c745a2ac5f9
p_fase |> WideCell

# ╔═╡ Cell order:
# ╠═099e3725-7bd5-4b09-a111-67fa7f8038d2
# ╠═5bca4fa1-c2df-40e9-95f7-8a9f8a077d65
# ╠═9fe5d4ec-f186-4ebb-a648-0fe4a9d80508
# ╠═322b02bc-b14c-47f4-9993-fd41739e3dec
# ╠═c1b49efe-f5a8-4770-8b36-7f1780921e56
# ╠═f78eb875-a7ee-4aea-a58a-e763cd5da7c3
# ╠═dddbcd5b-28e4-411d-a011-485b3baa9ffa
# ╠═29a9a12e-9ad5-4cb5-bb98-1971b4fde9c3
# ╠═0727fbfa-9c0e-4b53-b914-02e47673a80d
# ╠═4a29c687-339d-4c1a-8eeb-fa1b212f1350
# ╠═f5307e9d-6e63-4286-8b8a-bc04b6c3d699
# ╠═20be0435-313f-43db-94a5-a94f05c0b211
# ╠═4a064a67-14fb-4c26-9194-5dc0bc8e7518
# ╠═68c25c44-3376-41ef-b3fb-1c745a2ac5f9
