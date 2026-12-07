function theta = zenithAngle(h, DG, p)
%UPLINK.ZENITHANGLE  Common zenith angle for a satellite at altitude h that is
%equidistant from two ground stations separated by DG (thesis Eqs. 21-22).
if nargin < 3, p = uplink.params(); end
alpha = DG / (2 * p.ER);                      % geocentric half-angle
R     = p.ER + h;
z     = sqrt(p.ER^2 + R^2 - 2 * p.ER * R * cos(alpha));
ratio = (R * cos(alpha) - p.ER) / z;
theta = acos(max(-1, min(1, ratio)));
end
