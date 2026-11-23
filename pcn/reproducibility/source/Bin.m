function s=Bin(k,N)
 base=2.^(N-1:-1:0);
 b=floor(k./base);
 s=mod(b,2);
endfunction

