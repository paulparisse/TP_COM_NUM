%% Test

% Encode. 
seq = [1, 0];
expected = [1, 1, 0, 1, 0, 1, 1, 1];
encoded_seq = cc_encode(seq, poly2trellis(3, [7, 5], 7));

disp(expected);
disp(encoded_seq);