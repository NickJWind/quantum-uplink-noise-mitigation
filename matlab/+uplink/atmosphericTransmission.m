function eta_a = atmosphericTransmission(h, theta, p)
%UPLINK.ATMOSPHERICTRANSMISSION  Exponential extinction integrated along the
%curved slant path with an exponential altitude profile (thesis Eq. 25).
z = uplink.slantRange(h, theta, p);
if z <= 0
    eta_a = 1;
    return
end
altitude = @(y) sqrt(p.ER^2 + y.^2 + 2*y*p.ER*cos(theta)) - p.ER;
column   = integral(@(y) exp(-altitude(y) / p.scale_height), 0, z);
eta_a    = exp(-p.extinction * column);
end
