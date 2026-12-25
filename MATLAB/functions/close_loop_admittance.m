function closed = close_loop_admittance(Yibr, Zgrid)
%CLOSE_LOOP_ADMITTANCE Compute the closed-loop frequency responses
% resulting from the interconnection of the IBRs and the RoS

% Yibr and Zgrid must share the same global dq reference frame,
% input-output ordering, and frequency grid

% The interconnection follows the adopted current sign convention,
% resulting in the feedback operators (I - Yibr*Zgrid) and
% (I - Zgrid*Yibr)

N = size(Yibr, 1);
nfreq = size(Yibr, 3);

% Initialise closed-loop admittance and impedance matrices
closed.Y = complex(zeros(size(Yibr)));
closed.Z = complex(zeros(size(Yibr)));

I = eye(N);

% Evaluate the closed-loop interconnection at each frequency
for freq = 1:nfreq
    Yf = Yibr(:,:,freq);
    Zf = Zgrid(:,:,freq);

    closed.Y(:,:,freq) = (I - Yf*Zf) \ Yf;
    closed.Z(:,:,freq) = (I - Zf*Yf) \ Zf;
end

end