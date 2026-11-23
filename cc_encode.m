function c = cc_encode(u, trellis)
    q = 0;
    n = log2(trellis.numOutputSymbols);
    c = zeros(1,length(u)*n);
    for i = 1 : length(u)
        out = oct2dec(trellis.outputs(q + 1, u(i) + 1));
        c((i - 1) * n + 1 : i * n) = de2bi(out, n, 'left-msb');

        q = trellis.nextStates(q + 1, u(i) + 1);
    end

    best_bit = how_to_close(trellis);

    while q ~= 0 
        b = best_bit(q + 1);
        out = oct2dec(trellis.outputs(q + 1, b + 1));
        c(end + 1 : end + n) = de2bi(out, n, 'left-msb');
        q = trellis.nextStates(q + 1, b + 1);
    end 
end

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




