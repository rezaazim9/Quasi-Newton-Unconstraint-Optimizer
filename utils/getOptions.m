function opts = getOptions(userOpts)
% Object which include every cosntant of Algorithms 

    defaults.max_iter    = 200;
    defaults.tol_grad    = 1e-6;
    defaults.hist     = true;
    defaults.alpha0      = 1.0;    
    defaults.c1          = 1e-4;
    defaults.c2          = 0.9;
    defaults.wolfe_max_iters = 50;
    defaults.wolfe_max_zoom  = 50;
    defaults.wolfe_alpha_max = 50;

    if nargin < 1 || isempty(userOpts)
        opts = defaults;
        return;
    end

    opts = defaults;
    fns = fieldnames(userOpts);
    for i = 1:numel(fns)
        opts.(fns{i}) = userOpts.(fns{i});
    end
end
