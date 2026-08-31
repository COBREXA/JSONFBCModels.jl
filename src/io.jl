
A.load(type::Type{JSONFBCModel}, filename::String) =
    JSONFBCModel(JSON.parsefile(filename; dicttype = Dict{String,Any}))

A.load_from_string(type::Type{JSONFBCModel}, data::String) =
    JSONFBCModel(JSON.parse(data; dicttype = Dict{String,Any}))

A.save(model::JSONFBCModel, filename::String) =
    open(f -> JSON.print(f, model.json), filename, "w")

A.save_to_string(model::JSONFBCModel) = JSON.json(model.json)

A.filename_extensions(type::Type{JSONFBCModel}) = ["json", "JSON"]
