function P = ga_preset(name)
%GA_PRESET Search settings of the legacy GA parameter optimisers.
%   Parameter vector x = [alpha*scale, k, L, I]:
%     alpha  decay rate of the weighted SM average (0..1)
%     k      window length in days (integer)
%     L      slope of the VI-SM linear relation
%     I      intercept
%
%   name        legacy source
%   'r2_1'      USA_NEW/fun_opt_K_R2_1.m
%   'simple'    USA_NEW/fun_opt_K_R2_1_SIMPLE.m   (used by a4_prepare_Parameters.m)
%   'minus'     USA_NEW/fun_opt_K_R2_1_MINUS.m    (refit of poorly fitted cells)
%   'remedhus'  REMEDHUS/Max_Rsquared_test/fun_opt_K_R2_1.m

P = struct('x0', [], 'lb', [], 'ub', [], 'intcon', 2, 'alphaScale', 1, ...
    'MaxGenerations', [], 'FunctionTolerance', []);

switch lower(name)
    case 'r2_1'
        P.x0 = [0.98 100 0.3 0.1];
        P.lb = [0 2 0 -1];
        P.ub = [1 365 1 1];
    case 'simple'
        P.x0 = [1 100 0.3 0.1];
        P.lb = [0 2 -0.5 -1];
        P.ub = [1 365 0.5 1];
        P.FunctionTolerance = 1e-4;
    case 'minus'
        P.x0 = [950 200 0.05 0.18];
        P.lb = [500 2 0 -0.1];
        P.ub = [1000 365 0.9 0.4];
        P.intcon = [1 2];
        P.alphaScale = 1000;
        P.MaxGenerations = 600;
        P.FunctionTolerance = 1e-5;
    case 'remedhus'
        P.x0 = [0.98 100 0.2 0.2];
        P.lb = [0 2 0 -1];
        P.ub = [1 365 1 1];
    otherwise
        error('smd:ga_preset:unknown', 'Unknown GA preset "%s".', name);
end
end
