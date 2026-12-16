function [maxErr, err] = assertError(val, ref, args)
    arguments
        val 
        ref 
        args.ErrRel = 1e-2; 
        args.ErrAbs = 1e-2; 
    end    
    
    err = abs(double(val)-double(ref))./(max(abs(double(ref)*args.ErrRel), args.ErrAbs*ones(size(ref))));
    
    maxErr = max(err, [], 'all');
    
    assert(maxErr<1, "Error norm must be smaller than one")

end