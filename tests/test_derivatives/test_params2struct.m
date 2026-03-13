function paramsStruct = test_params2struct(params)
    names = fieldnames(params);
    for iName = 1:numel(names)
        paramsStruct(iName).NameMap = names{iName};
        paramsStruct(iName).Index = 1;
        paramsStruct(iName).Value = params.(names{iName});
    end
end