function c = cc_decode(y, trellis)
    % With the convention that we use the modulation: x  = 1 - 2 * c.
    n = log2(trellis.numOutputSymbols);

    Nq = trellis.numStates;

    K = length(y)/n;
    

    % State array to remember all the path taken. 
    prev_state = inf(Nq, K);
    prev_bit = inf(Nq, length(y)/n);
    
    % Two arrays of metric: next_metric is calculated by reading a new
    % encoded message 
    prev_metric = inf(Nq, 1); prev_metric(1) = 0;
    next_metric = inf(Nq, 1);

    out_dec  = oct2dec(trellis.outputs); % Bottleneck of the code so we precalculate it.
    out_code = reshape(int2bit(out_dec(:), n), n, Nq, 2);   % taille n x Nq x 2  
    
    for t = 1 : K
        for q = 0 : Nq - 1 
            if(prev_metric(q + 1) ~= inf)

                s = y((t - 1) * n + 1: t * n);

                for b = 0 : 1
                    c = out_code(:, q + 1, b + 1);

                    q_next = trellis.nextStates(q + 1, b + 1);
                    
                    distance = sum(s' .* c);
                    current_metric = prev_metric(q + 1) + distance;

                    if(current_metric < next_metric(q_next + 1))
                        prev_state(q_next + 1, t) = q;
                        prev_bit(q_next + 1, t) = b;

                        next_metric(q_next + 1) = current_metric;
                    end 
                    
                end 
            end 
        end
        prev_metric = next_metric;
        next_metric = inf(Nq, 1);
    end
    
    % Backtracking
    q = 0;
    for t = K : -1 : 1

        prev_q = prev_state(q + 1, t);
        b = prev_bit(q + 1, t);

        c(t) = b;

        q = prev_q;

    end 
end





