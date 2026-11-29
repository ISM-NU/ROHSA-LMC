# Guard for docs/README.md: an index entry names a record, the question it asks and its kind.
# Result numbers and review state live in the record's own status line, so a second copy cannot
# drift. This file is identical in every repo that has a docs index.
using Test

const DOCS_DIR = normpath(joinpath(@__DIR__, "..", "docs"))
const DOCS_INDEX = joinpath(DOCS_DIR, "README.md")

# Entries are list items; indented lines continue the item above them.
function index_entries(path)
    entries = String[]
    for line in eachline(path)
        if startswith(line, "- ") || startswith(line, "* ")
            push!(entries, line)
        elseif startswith(line, " ") && !isempty(entries) && !isempty(strip(line))
            entries[end] *= " " * strip(line)
        end
    end
    return entries
end

# What remains of an entry once code spans, link targets, file names, dates and commit hashes
# are removed. Any digit left in it is a result number or a count.
function entry_prose(entry)
    s = replace(entry, r"`[^`]*`" => " ")
    s = replace(s, r"\]\([^)]*\)" => "]")
    s = replace(s, r"\S+\.(md|py|jl|toml|json|txt|sh|slurm|log|out|png|pdf|tsv|csv)\b" => " ")
    s = replace(s, r"\b\d{4}-\d{2}-\d{2}\b" => " ")
    s = replace(s, r"\b(19|20)\d\d\b" => " ")
    s = replace(s, r"\b(?=[0-9a-f]*\d)[0-9a-f]{7,40}\b" => " ")
    return s
end

@testset "docs index" begin
    entries = index_entries(DOCS_INDEX)
    @test !isempty(entries)

    @testset "entries carry no result number" begin
        for entry in entries
            @test !occursin(r"\d", entry_prose(entry))
        end
    end

    @testset "listed paths exist" begin
        for entry in entries
            m = match(r"^[-*] `([^`]+)`", entry)
            m === nothing && continue
            path = m.captures[1]
            (endswith(path, ".md") || endswith(path, "/")) || continue
            @test ispath(normpath(joinpath(DOCS_DIR, path)))
        end
    end
end
