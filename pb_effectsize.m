function [A, tau, dof] = pb_effectsize(x, y)
    %%
    n_x = length(x);
    n_y = length(y);

    %%
    x = x(:);
    y = y(:);

    R_ik = tiedrank([x; y]);
    R_ikx = tiedrank(x);
    R_iky = tiedrank(y);
    R_ix = mean(R_ik(1:n_x));
    R_iy = mean(R_ik((n_x + 1):end));
    
    A = 1 - 1/n_x*(R_iy - (n_y + 1)/2);

    %% Separated samples scenario (3.5.3)
    if A == 1
        A = 1 - 1/(2*n_x*n_y);
        S_xsq = 1/(4*n_x);
        S_ysq = 1/(4*n_y);
    elseif A == 0
        A = 1/(2*n_x*n_y);
        S_xsq = 1/(4*n_x);
        S_ysq = 1/(4*n_y);
    else
        if n_x == 1
            S_xsq = 0;
        else
            S_xsq = 1/(n_x - 1) * sum((R_ik(1:n_x) - R_ikx - R_ix + (n_x + 1)/2).^2);
        end

        if n_y == 1
            S_ysq = 0;
        else
            S_ysq = 1/(n_y - 1) * sum((R_ik((n_x + 1):end) - R_iky - R_iy + (n_y + 1)/2).^2);
        end
    end

    %% Confidence interval using the approximation by a t-distribution (3.7.2)
    tau = 1/(n_x*n_y)*sqrt(n_x*S_xsq + n_y*S_ysq);
    dof = (S_xsq/n_y + S_ysq/n_x)^2/((S_xsq/n_y)^2/(n_x - 1) + (S_ysq/n_x)^2/(n_y - 1));
end