function z = slantRange(h, theta, p)
%UPLINK.SLANTRANGE  Ground-to-satellite slant range z(h, theta) (thesis Eq. 20).
if nargin < 3, p = uplink.params(); end
ct = cos(theta);
z  = sqrt(h.^2 + 2 * h * p.ER + (p.ER * ct).^2) - p.ER * ct;
end
