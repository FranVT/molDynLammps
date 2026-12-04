# To read the dataframe to store


using DataFrames, CSV
using Statistics

using Plots, StatsBase

#=
    Functions
=#

import DataStrings

"""
    parse_datastring(s) -> NamedTuple | nothing

Devuelve `(edges, counts, centers)` si `s` tiene forma de histograma,
o `nothing` en cualquier otro caso (arreglos planos, vacíos tipados, etc.).
"""
function parse_datastring(s::AbstractString)
    # ⚠️ FORZAR la conversión: DataStrings.DataString es AbstractString,
    # pero `strip` conserva el subtipo → `match` falla.
    t = strip(String(s))

    isempty(t) && return nothing

    # Arreglos vacíos tipados: "Float64[]", "Int64[]", "Any[]", "[]", etc.
    occursin(r"^[A-Za-z_][A-Za-z0-9_]*\[\]$", t) && return nothing
    t == "[]" && return nothing

    # Histograma: (domain = a:s:b, range = [...])
    pat = r"^\(domain\s*=\s*([-+]?\d*\.?\d+(?:[eE][-+]?\d+)?)" *
          r"\s*:\s*([-+]?\d*\.?\d+(?:[eE][-+]?\d+)?)"        *
          r"\s*:\s*([-+]?\d*\.?\d+(?:[eE][-+]?\d+)?)"        *
          r"\s*,\s*range\s*=\s*\[([^\]]*)\]\)\s*$"

    m = match(pat, t)
    m === nothing && return nothing   # ← antes: error, ahora: señal de "no es histograma"

    a  = parse(Float64, m.captures[1])
    st = parse(Float64, m.captures[2])
    b  = parse(Float64, m.captures[3])

    edges  = collect(a:st:b)
    body   = strip(m.captures[4])
    counts = isempty(body) ? Int[] : parse.(Int, strip.(split(body, ",")))

    length(edges) == length(counts) + 1 ||
        @warn "Inconsistencia edges=$(length(edges)) vs counts=$(length(counts))"

    centers = (edges[1:end-1] .+ edges[2:end]) ./ 2
    return (edges = edges, counts = counts, centers = centers)
end


"""
    convert_from_any(s::Any)

Convierte un `String` a un tipo de datos Julia adecuado, detectando automáticamente si
representa un número, booleano, `nothing`, `missing`, arreglo, tupla o diccionario.

La conversión sigue este orden:
1. `nothing`, `missing`, `true`, `false` literales.
2. Números enteros y de punto flotante.
3. Expresiones estructuradas (arrays `[...]`, diccionarios `Dict(...)`, tuplas `(...)`) usando `eval(Meta.parse())`.
4. Si nada funciona, devuelve el `String` original.

!!! warning "Seguridad"
    El uso de `eval` en datos no confiables puede ejecutar código arbitrario.
    Esta función solo evalúa expresiones que comienzan con `[`, `Dict(` o `(`, pero
    sigue siendo recomendable usarla solo con datos generados internamente.

# Ejemplos
```julia
convert_from_string("123")         # 123 (Int64)
convert_from_string("3.14")        # 3.14 (Float64)
convert_from_string("[1,2,3]")     # [1, 2, 3] (Vector{Int64})
convert_from_string("Dict(1=>2)")  # Dict(1=>2) (Dict{Int64,Int64})
convert_from_string("nothing")     # nothing
convert_from_string("texto")       # "texto" (String)

Done by deepseek.
"""
function convert_from_any(s::Any)

    # ── 0. Passthrough de tipos ya computables ───────────────────────
    s isa Int64                && return s
    s isa Float64              && return s
    s isa Bool                 && return s
    s isa AbstractVector       && return s
    s isa AbstractDict         && return s
    s === nothing              && return nothing
    s === missing              && return missing

    # ── 0b. DataString → intentar histograma, si no, recursión como String ──
    if s isa DataStrings.DataString
        p = try
            parse_datastring(s)
        catch err
            @warn "Error en parse_datastring sobre DataString" exception=err
            nothing
        end
        p !== nothing && return p                    # ✅ es un histograma
        # No lo es → convertimos a String y seguimos por el flujo normal
        return convert_from_any(String(s))           # ← clave
    end

    s isa AbstractString || return s
    s = strip(s)

    # ── 1. Literales ─────────────────────────────────────────────────
    s == "nothing" && return nothing
    s == "missing" && return missing
    s == "true"    && return true
    s == "false"   && return false

    # ── 2. Números ───────────────────────────────────────────────────
    try; return parse(Int,     s); catch; end
    try; return parse(Float64, s); catch; end

    # ── 3. DataString-lookalike que llegó como String puro ───────────
    if occursin(r"^\(domain\s*=", s) && occursin(r"range\s*=", s)
        p = parse_datastring(s)
        p !== nothing && return p
    end

    # ── 4. Expresiones estructuradas ─────────────────────────────────
    looks_structured =
        (startswith(s, '[')     && endswith(s, ']'))    ||
        (startswith(s, "Dict(") && endswith(s, ')'))    ||
        (startswith(s, '(')     && endswith(s, ')'))    ||
        occursin(r"^\w*\[\]$", s)                        # "Float64[]", "Int64[]"

    if looks_structured
        try
            return eval(Meta.parse(s))
        catch
        end
    end

    # ── 5. Fallback ──────────────────────────────────────────────────
    @warn "No conversion done for: $(repr(s))"
    return s
end

"""
convert_dataframe(df::DataFrame)

Transform each column into computational information
"""
function convert_dataframe(df::DataFrame)
# Create the new dataframe to store the data
df_new = DataFrame();

# Suponiendo que df es tu DataFrame
for col in names(df)
    # Aplica la conversión a cada elemento de la columna
    df_new[!, col] = convert_from_any.(df[!, col])
end

return df_new
end

"""
    extract_connectivity_analysis(DIR_DATA::String)
Get the averages
"""
function extract_connectivity_analysis(DIR_DATA::String)

    # Read the directory 
    files=readdir(DIR_DATA);

    # Get only those of the structure factor
    files=filter(s -> occursin("connectivity_analysis_", s), files);

    # Read the files
    df_files=[CSV.read(joinpath(DIR_DATA,file), DataFrame) for file in files];

    # Create one dataframe
    df_data = reduce(vcat,df_files)
  
    # Convert the information into computational data
    #df_data = convert_dataframe(df_files)
    foreach(col -> df_data[!, col] = convert_from_any.(df_data[!, col]), names(df_data))


    return  df_data

end


# Functions for the analysis
"""
    combine_histograms(hists) -> NamedTuple(edges, counts, centers)

Suma (concatena) una colección de histogramas alineados al mismo paso.
- Ignora histogramas vacíos (Float64[]).
- Si los inicios o pasos difieren, realinea al grid común más fino.
"""

"""
    combine_histograms(hists; strict=false) -> NamedTuple(edges, counts, centers)

Suma histogramas que comparten el mismo paso `s` pero pueden tener longitudes
distintas y/o `edges`/`counts` desalineados.

Reparación integrada:
- Para cada histograma, se extrae el paso `s` de sus dos primeros bordes
  (que sí son fiables) y se RECONSTRUYE `edges` a partir de `counts`:
        edges = a + s*(0:n)   con n = length(counts)
  → garantiza `length(edges) == length(counts) + 1` siempre.

Opciones:
- `strict=true`: en vez de reparar, descarta los histogramas cuyo
  `length(edges) != length(counts) + 1` original (útil para auditar).
"""
function combine_histograms(hists; strict::Bool = false)
    # ── 1. Filtrar vacíos ───────────────────────────────────────────
    hs = [h for h in hists if !isempty(h.counts)]
    isempty(hs) && return (edges = Float64[], counts = Int[], centers = Float64[])

    # ── 2. Modo estricto: descartar inconsistentes ANTES de reparar ──
    if strict
        bad = filter(h -> length(h.edges) != length(h.counts) + 1, hs)
        isempty(bad) ||
            @warn "Excluyendo $(length(bad)) histogramas con edges/counts inconsistentes"
        hs = filter(h -> length(h.edges) == length(h.counts) + 1, hs)
        isempty(hs) &&
            return (edges = Float64[], counts = Int[], centers = Float64[])
    end

    # ── 3. Paso común (de los dos primeros bordes, siempre fiables) ──
    steps = [h.edges[2] - h.edges[1] for h in hs]
    all(≈(steps[1]), steps) ||
        error("Los histogramas tienen pasos distintos: " *
              "$(unique(round.(steps, digits = 6)))")
    s = steps[1]

    # ── 4. REPARACIÓN: reconstruir edges desde counts ────────────────
    #    Cada histograma queda con length(edges) = length(counts) + 1.
    repaired = map(hs) do h
        n     = length(h.counts)
        a     = h.edges[1]                       # origen del histograma
        edges = a .+ s .* (0:n)                  # n+1 bordes, EXACTO
        centers = (edges[1:end-1] .+ edges[2:end]) ./ 2
        return (edges = edges, counts = h.counts, centers = centers)
    end

    # Diagnóstico opcional: cuántos se repararon
    nrep = count(((orig, rep),) -> length(orig.edges) != length(rep.edges),
                 zip(hs, repaired))
    nrep > 0 && !strict &&
        @debug "$(nrep)/$(length(hs)) histogramas tenían edges desalineados; reparados desde counts"

    # ── 5. Grid global: desde el mínimo inicio hasta el máximo fin ───
    a_glob = minimum(r.edges[1]   for r in repaired)
    b_glob = maximum(r.edges[end] for r in repaired)

    # Nº de bins = (b_glob - a_glob) / s, con corrección por redondeo
    nbins = round(Int, (b_glob - a_glob) / s)
    edges = a_glob .+ s .* (0:nbins)             # nbins + 1 bordes, EXACTO

    total = zeros(Int, nbins)

    # ── 6. Acumular con offsets ──────────────────────────────────────
    for r in repaired
        offset = round(Int, (r.edges[1] - a_glob) / s)
        n      = length(r.counts)
        # ahora SIEMPRE cabe: offset + n ≤ nbins por construcción
        total[(offset + 1):(offset + n)] .+= r.counts
    end

    centers = (edges[1:end-1] .+ edges[2:end]) ./ 2
    return (edges = edges, counts = total, centers = centers)
end


#=
function combine_histograms(hists)
    # 1. Descartar vacíos
    hs = [h for h in hists if !isempty(h.counts)]
    isempty(hs) && return (edges = Float64[], counts = Int[], centers = Float64[])

    # 2. Paso común
    steps = [h.edges[2] - h.edges[1] for h in hs]
    all(≈(steps[1]), steps) ||
        error("Pasos distintos: $(unique(round.(steps, digits = 6)))")
    s = steps[1]

    # 3. Origen y nº de bins — DESDE counts, no desde edges
    a     = minimum(h.edges[1] for h in hs)
    nbins = maximum(length(h.counts) for h in hs)   # ← clave

    # 4. Diagnóstico de inconsistencias
    nbad = count(h -> length(h.edges) != length(h.counts) + 1, hs)
    nbad > 0 && @warn "$(nbad)/$(length(hs)) histogramas tienen " *
                     "length(edges) ≠ length(counts)+1; se reconstruyen desde counts"

    # 5. Grid determinista: a, a+s, …, a+nbins*s
    edges = a .+ s .* (0:nbins)
    total = zeros(Int, nbins)

    # 6. Sumar con offsets, truncando si algún histograma se sale
    for h in hs
        offset = round(Int, (h.edges[1] - a) / s)
        n      = length(h.counts)
        if offset + n > nbins
            @warn "Histograma excede el grid; truncando (offset=$offset, n=$n, nbins=$nbins)"
            n = nbins - offset
        end
        total[(offset+1):(offset+n)] .+= h.counts[1:n]
    end

    centers = (edges[1:end-1] .+ edges[2:end]) ./ 2
    return (edges = edges, counts = total, centers = centers)
end
=#

#=
    Script
=#

# Paths and directories
DIR_MAIN = dirname(pwd());
DIR_DATA = joinpath(DIR_MAIN,"analyzed_data");
FILE_DAT = "dat.csv";
DIR_SAVE = joinpath(DIR_MAIN,"figures");

# Paths and directories
df_group=extract_connectivity_analysis(DIR_DATA);

# Select the categories that define a system
categories_system=[:phi,:chi_4,:temp,:damp,:tstep];

# Create categories to select different experiments (Just in case)
categories_experiment=[:time_heat,:time_isothermal];

# For id
categories_id = [categories_system; categories_experiment];

# Group by experiment
df_experiments = groupby(df_group,categories_experiment);

# Select one experiment
df_experiment = df_experiments[1];

    # Group by systems
    df_systems = groupby(df_experiment,categories_system);

    # Select one system
    df_system = df_systems[1];

        # Group by time instant
        df_time = groupby(df_system,:time_instant);

hists = df_time[end].hist_dist_euclidean
hists_combine = combine_histograms(hists)


        # Comparar: cada histograma como línea fina + el combinado como barras
p = plot(legend = false, xlabel = "x", ylabel = "conteo")

bar!(p, hists_combine.centers, hists_combine.counts, alpha = 0.7, color = :steelblue,
     bar_width = 1.3, label = "combinado")


for h in hists
    bar!(p, h.centers, h.counts, alpha = 0.2, color = :gray, bar_width = 1.2)
end
display(p)

# Alternativa: usar StatsBase.Histogram (útil para fit, mean, etc.)
#H = Histogram(hists_combine.edges, hists_combine.counts)
#mean(H)      # media ponderada
#std(H)
