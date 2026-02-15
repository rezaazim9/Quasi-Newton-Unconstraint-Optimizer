function out = appendHistory(out, x, f, g, alpha)
% History of x ,f , norm of g and alpha in each itaration
    out.x_hist = [out.x_hist, x]; 
    out.f_hist = [out.f_hist, f];
    out.grad_norm_hist = [out.grad_norm_hist, norm(g)];
    out.alpha_hist = [out.alpha_hist, alpha];
end
