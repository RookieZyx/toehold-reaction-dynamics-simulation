function R2 = r_squared(y_model, y_data)
%R_SQUARED  Coefficient of determination, as used for the "R" column of
%   Tables S1/S2:  R^2 = 1 - SS_res / SS_tot.
y_model = y_model(:);
y_data  = y_data(:);
R2 = 1 - sum((y_model - y_data).^2) / sum((y_data - mean(y_data)).^2);
end
