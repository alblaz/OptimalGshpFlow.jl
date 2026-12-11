#=
Private data (user decision 2026-12-11): manufacturer-derived parameter sets (catalog curves, fits
to data sheets) are kept out of the repository, in a directory of the user's, and plugged into the
generic models. The package ships open generic parameters only (see the README's data sources).
=#

"""
    data_dir() -> String

Directory of private data: `ENV["OPTIMALGSHPFLOW_DATA"]`, else `~/.optimalgshpflow/data`. Layout:
- `circulators/<name>.csv`: catalog curves of a circulator ([`read_circulator`](@ref) format);
- `valves.toml`, `compressors.toml`: one table per model, a `model` key naming the type
  (`"ElectronicValve"`, `"ThermostaticValve"`, `"ScrollCompressor"`) and its keyword arguments,
  plus free `source`/`notes` strings.
"""
data_dir() = get(ENV, "OPTIMALGSHPFLOW_DATA", joinpath(homedir(), ".optimalgshpflow", "data"))

_data_file(kind::Symbol, name) = kind === :circulator ? joinpath(data_dir(), "circulators", string(name) * ".csv") :
                                 kind === :valve ? joinpath(data_dir(), "valves.toml") :
                                 kind === :compressor ? joinpath(data_dir(), "compressors.toml") :
                                 throw(ArgumentError("unknown data kind $kind (:circulator, :valve, :compressor)"))

"""
    has_data(kind, name) -> Bool

Whether the private data directory ([`data_dir`](@ref)) holds the entry `name` of `kind`
(`:circulator`, `:valve`, `:compressor`).
"""
function has_data(kind::Symbol, name)
    f = _data_file(kind, name)
    isfile(f) || return false
    kind === :circulator && return true
    return haskey(TOML.parsefile(f), string(name))
end

"""
    data_names(kind) -> Vector{String}

Names of the private entries of `kind` (`:circulator`: the CSV files of `circulators/`; `:valve`,
`:compressor`: the tables of the TOML file); empty without private data.
"""
function data_names(kind::Symbol)
    if kind === :circulator
        d = joinpath(data_dir(), "circulators")
        return isdir(d) ? sort([splitext(f)[1] for f in readdir(d) if endswith(f, ".csv")]) : String[]
    end
    f = _data_file(kind, "")
    return isfile(f) ? sort(collect(keys(TOML.parsefile(f)))) : String[]
end

# the types a data file may name, and their constructors (no evaluation of names from a file)
const _DATA_MODELS = Dict{String, Any}()

"""
    load_data(kind, name)

The model `name` of `kind` from the private data directory ([`data_dir`](@ref)): a
[`CatalogCirculator`](@ref) (`:circulator`), or the valve or compressor model its table names,
built with the table's parameters (`:valve`, `:compressor`). An error if the entry is missing.
"""
function load_data(kind::Symbol, name)
    f = _data_file(kind, name)
    isfile(f) || throw(ArgumentError("no private data file $f (set ENV[\"OPTIMALGSHPFLOW_DATA\"]; see `data_dir`)"))
    kind === :circulator && return read_circulator(f; name = string(name))
    tables = TOML.parsefile(f)
    haskey(tables, string(name)) || throw(ArgumentError("no entry [$name] in $f"))
    t = tables[string(name)]
    m = get(t, "model", "")
    haskey(_DATA_MODELS, m) || throw(ArgumentError("[$name] in $f: model \"$m\" is not one of $(sort(collect(keys(_DATA_MODELS))))"))
    kw = (Symbol(k) => v for (k, v) in t if !(k in ("model", "source", "notes")))
    return _DATA_MODELS[m](; kw...)
end

_DATA_MODELS["ElectronicValve"] = ElectronicValve
_DATA_MODELS["ThermostaticValve"] = ThermostaticValve
_DATA_MODELS["ScrollCompressor"] = ScrollCompressor
