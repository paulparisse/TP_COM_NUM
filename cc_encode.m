function c = cc_encode(u, trellis)
    q = 0;
    n = log2(trellis.numOutputSymbols);
    c = zeros(1,length(u)*n);

    out_dec  = oct2dec(trellis.outputs); % Bottleneck of the code so we precalculate it.
    
    for i = 1 : length(u)
        out = out_dec(q + 1, u(i) + 1);
        c((i - 1) * n + 1 : i * n) = bitget(out, n:-1:1);

        q = trellis.nextStates(q + 1, u(i) + 1);
    end

    for k = 1 : log2(trellis.numStates) 
        q_next0 = trellis.nextStates(q + 1, 0 + 1);
        q_next1 = trellis.nextStates(q + 1, 1 + 1);
        if(q_next0 < q_next1)
            b = 0;
            q_next = q_next0;
        else
            b = 1;
            q_next = q_next1;
        end 
        out = oct2dec(trellis.outputs(q + 1, b + 1));
        q = q_next;
        c(end + 1 : end + n) = bitget(out, n:-1:1);
    end 
end

% Old version - iterate through all the path to find the best one. 
function best_bit = how_to_close(trellis)

    Nstates = trellis.numStates;
    dist = inf(Nstates, 1); dist(1) = 0;
    best_bit = zeros(Nstates, 1);

    changing = true;
    while changing
        changing = false;
        for q = 0 : Nstates - 1
            for b = 0 : 1
                next_q = trellis.nextStates(q + 1, b + 1);
                if dist(next_q + 1) + 1 < dist(q + 1)
                    dist(q + 1) = dist(next_q + 1) + 1;
                    best_bit(q + 1) = b;
                    changing = true;
                end 
            end
        end
    end 
end




