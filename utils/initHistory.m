function out = initHistory(x0)
% Initializer of History object
    out.x0 = x0;
    out.x_hist = [];
    out.f_hist = [];
    out.grad_norm_hist = [];
    out.alpha_hist = [];
    out.iter = 0;
    out.status = 'running';
end
