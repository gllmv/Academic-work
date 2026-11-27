function t_settle = tot_settling_time_f(signal, time, tol)
% Computes settling time for a signal assumed to converge to zero
% using absolute tolerance band [-tol, +tol].

    if length(signal) ~= length(time)
        error('Signal and time vectors must be the same length.');
    end

    % Find last point where signal is outside [-tol, +tol]
    out_of_bounds = (signal < -tol) | (signal > tol);
    last_out_index = find(out_of_bounds, 1, 'last');

    if isempty(last_out_index)
        % Signal always within bounds
        t_settle = time(1);
    elseif last_out_index >= length(time)
        % Settling point is outside the range
        t_settle = NaN;
    else
        % Ensure index is within bounds
        if last_out_index + 1 <= length(time)
            t_settle = time(last_out_index + 1);
        else
            t_settle = time(end);  % fallback
        end
    end
end



%tot_settling_time_f(out.X.Data,out.Thrustout.Time,0.1)