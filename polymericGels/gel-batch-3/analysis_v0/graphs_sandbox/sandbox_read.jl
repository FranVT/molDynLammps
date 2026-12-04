# To read the dataframe to store


using DataFrames, CSV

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

#=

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
        df_time = groupby(df_system,:time_instant)
=#
