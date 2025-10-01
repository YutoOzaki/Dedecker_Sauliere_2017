function [U, V, gam_hat_x, gam_hat_y, H, G, H_bar, G_bar] = ustat_ds(X, Y)
    %%
    H = arrayfun(@(t) sum(Y > t, "omitnan") + 0.5*sum(Y == t, "omitnan"), X);
    H = H./sum(~isnan(Y));
    H(isnan(X)) = NaN;
    H_bar = mean(H, "omitnan");
    n = numel(H);
    gam_hat_x = arrayfun(@(k) sum((H(1:(n - k + 1)) - H_bar).*(H(k:n) - H_bar), "omitnan"), 1:n)./sum(~isnan(H));
    
    %%
    G = arrayfun(@(t) sum(X < t, "omitnan") + 0.5*sum(X == t, "omitnan"), Y);
    G = G./sum(~isnan(X));
    G(isnan(Y)) = NaN;
    G_bar = mean(G, "omitnan");
    m = numel(G);
    gam_hat_y = arrayfun(@(l) sum((G(1:(m - l + 1)) - G_bar).*(G(l:m) - G_bar), "omitnan"), 1:m)./sum(~isnan(G));
    
    %%
    V = gam_hat_x(1) + 2*sum(gam_hat_x) + n/m*(gam_hat_y(1) + 2*sum(gam_hat_y));

    %%
    U = 1/(sum(~isnan(X))*sum(~isnan(Y)))*sum(arrayfun(@(y) sum(X < y, "omitnan") + 0.5*sum(X == y, "omitnan"), Y));
end