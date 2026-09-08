# Numerical line-search refinement; original source remains in vendor/.
function optimize_start(x0,d,c,q,s;aware=false)
    x=Float64.(x0); iterations=0; reason="maximum_iterations"
    for iter in 1:s["max_iterations"]
        iterations=iter
        f,g,H=objective(x,d,c,q;aware)
        if !(isfinite(f)&&all(isfinite,g)&&all(isfinite,H)); reason="nonfinite"; break end
        if maximum(abs.(g))<s["gradient_tolerance"]; reason="gradient"; break end
        ev=eigvals(Symmetric(H)); shift=max(0.0,1e-4-minimum(ev))
        step=-(Symmetric(H)+shift*I)\g
        if norm(step)>3; step*=3/norm(step) end
        slope=dot(g,step); scale=1.0; accepted=false
        for bt in 1:35
            candidate=x+scale*step
            nf=objective(candidate,d,c,q;aware,derivatives=false)[1]
            if isfinite(nf)&&nf<=f+1e-4*scale*slope
                x=candidate; accepted=true; break
            end
            # Near a stationary point, sequential likelihood summation can obscure
            # an improvement smaller than its rounding error. Preserve the original
            # gradient criterion; accept only a substantially improved gradient.
            if isfinite(nf) && nf<=f+64eps(abs(f))
                _,cg,_=objective(candidate,d,c,q;aware)
                if all(isfinite,cg) && maximum(abs.(cg)) < .5maximum(abs.(g))
                    x=candidate;accepted=true;break
                end
            end
            scale*=0.5
        end
        if !accepted; reason="line_search"; break end
    end
    f,g,H=objective(x,d,c,q;aware)
    (theta=x,nll=f,gradient=g,hessian=H,iterations=iterations,reason=reason)
end
