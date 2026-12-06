function [Intercept_min, Slope_min, Intercept_max, Slope_max] = fun_VTCI_boundary(vi, minLST, maxLST )

            mdl = fitlm(vi,minLST,'linear','RobustOpts','on');
            Intercept_min  = table2array(mdl.Coefficients(1,1));
            Slope_min = table2array(mdl.Coefficients(2,1));
                        
            mdl = fitlm(vi,maxLST,'linear','RobustOpts','on');
            Intercept_max  = table2array(mdl.Coefficients(1,1));
            Slope_max = table2array(mdl.Coefficients(2,1));

end

