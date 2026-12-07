function k = poissonSample(rs, mu)
%POISSONSAMPLE  Poisson random number without the Statistics Toolbox.
%   Knuth's method for small means, rounded normal approximation for large.
mu = max(mu, 0);
if mu < 50
    L = exp(-mu);
    k = 0;
    prodU = rand(rs);
    while prodU > L
        k = k + 1;
        prodU = prodU * rand(rs);
    end
else
    k = max(0, round(mu + sqrt(mu) * randn(rs)));
end
end
