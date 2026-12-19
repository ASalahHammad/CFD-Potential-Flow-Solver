function [dF1, dF2] = centralGrad(F, h1, h2)
    dF1 = cdiff(F, h1);          % along eta1
    dF2 = cdiff(F.', h2).';      % along eta2
end

function dF = cdiff(F, h)
    left  = 3*F(:,1)   - 3*F(:,2)     + F(:,3);
    right = 3*F(:,end) - 3*F(:,end-1) + F(:,end-2);
    Fg = [left, F, right];
    dF = (Fg(:,3:end) - Fg(:,1:end-2)) / (2*h);
end