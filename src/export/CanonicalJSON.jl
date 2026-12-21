# SPDX-FileCopyrightText: Copyright © 2026 SalatielBM22
# SPDX-License-Identifier: MPL-2.0
# Canonical ASCII-escaped UTF-8 compact sorted-key JSON serializer matching Python:
#   json.dumps(obj, sort_keys=True, separators=(",", ":"), ensure_ascii=True).encode("utf-8")

function _write_json_escaped_string(io::IO, s::AbstractString)
    write(io, '"')
    for ch in s
        cp = UInt32(ch)
        if ch == '"'
            write(io, "\\\"")
        elseif ch == '\\'
            write(io, "\\\\")
        elseif ch == '\b'
            write(io, "\\b")
        elseif ch == '\f'
            write(io, "\\f")
        elseif ch == '\n'
            write(io, "\\n")
        elseif ch == '\r'
            write(io, "\\r")
        elseif ch == '\t'
            write(io, "\\t")
        elseif cp < 0x20 || (0x7f <= cp <= 0xffff)
            Printf.@printf(io, "\\u%04x", cp)
        elseif cp > 0xffff
            # UTF-16 surrogate pair matching Python json.dumps(..., ensure_ascii=True)
            u = cp - 0x10000
            hi = 0xd800 + (u >> 10)
            lo = 0xdc00 + (u & 0x3ff)
            Printf.@printf(io, "\\u%04x\\u%04x", hi, lo)
        else
            write(io, ch)
        end
    end
    write(io, '"')
end

function _format_python_float(x::Float64)::String
    isfinite(x) || throw(ArgumentError("Non-finite float ($x) cannot be canonically serialized to JSON"))
    if x == 0.0
        return signbit(x) ? "-0.0" : "0.0"
    end
    neg = signbit(x)
    s = string(abs(x))
    idx = findfirst('e', s)
    mant, dec_exp = if idx !== nothing
        m = rstrip(replace(s[1:(idx - 1)], "." => ""), '0')
        m, parse(Int, s[(idx + 1):end])
    else
        dp = findfirst('.', s)
        if dp === nothing
            m = rstrip(s, '0')
            m, length(s) - 1
        else
            int_p = s[1:(dp - 1)]
            frac_p = s[(dp + 1):end]
            combined = int_p * frac_p
            nz = findfirst(!=('0'), combined)
            m = rstrip(combined[nz:end], '0')
            m, length(int_p) - nz
        end
    end
    prefix = neg ? "-" : ""
    if -4 <= dec_exp <= 15
        if dec_exp >= 0
            n_int = dec_exp + 1
            if length(mant) <= n_int
                return prefix * mant * repeat("0", n_int - length(mant)) * ".0"
            else
                return prefix * mant[1:n_int] * "." * mant[(n_int + 1):end]
            end
        else
            return prefix * "0." * repeat("0", -dec_exp - 1) * mant
        end
    end
    mant_fmt = length(mant) == 1 ? mant : (mant[1:1] * "." * mant[2:end])
    sgn = dec_exp < 0 ? "-" : "+"
    return prefix * mant_fmt * "e" * sgn * lpad(string(abs(dec_exp)), 2, '0')
end

function _write_canonical_json(io::IO, val)
    if val === nothing
        write(io, "null")
    elseif val isa Bool
        write(io, val ? "true" : "false")
    elseif val isa Integer
        write(io, string(val))
    elseif val isa AbstractFloat
        write(io, _format_python_float(Float64(val)))
    elseif val isa AbstractString
        _write_json_escaped_string(io, val)
    elseif val isa AbstractVector
        write(io, '[')
        for i in eachindex(val)
            i > firstindex(val) && write(io, ',')
            _write_canonical_json(io, val[i])
        end
        write(io, ']')
    elseif val isa AbstractDict
        ks = sort!(String[String(k) for k in keys(val)])
        write(io, '{')
        for (idx, k) in enumerate(ks)
            idx > 1 && write(io, ',')
            _write_json_escaped_string(io, k)
            write(io, ':')
            _write_canonical_json(io, val[k])
        end
        write(io, '}')
    else
        throw(ArgumentError("Unsupported JSON value type: $(typeof(val))"))
    end
end

"""
    canonical_json_string(val) -> String

Serialize `val` as `CANONICAL_JSON_UTF8_SORTED_KEYS_COMPACT`, byte-for-byte identical to
Python `json.dumps(obj, sort_keys=True, separators=(",", ":"), ensure_ascii=True)`.
"""
function canonical_json_string(val)::String
    io = IOBuffer()
    _write_canonical_json(io, val)
    return String(take!(io))
end

canonical_json_bytes(val)::Vector{UInt8} = Vector{UInt8}(codeunits(canonical_json_string(val)))
