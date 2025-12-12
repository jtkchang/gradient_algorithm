function dx = coupledOscillators(t, x, zt, z, alpha)
count = 5;
V = x(1:count); 
m = x(count + 1:2 * count); 
n = x(2 * count + 1:3 * count); 
h = x(3 * count + 1:4 * count);

u = interp1(zt, z, t);
psi = 1;

dx = zeros(count,1);

dx(1:count) = -120 * (m.^3) .* h .* (V - 115) - 36 * (n.^4) .* (V + 12) - 0.3 * (V - 10.613) + 12 - u - alpha * (count * V - sum(V));

am = psi * (0.1 * (25 - V)) ./ (exp(0.1 * (25 - V)) - 1);
bm = psi * 4 * exp(-V / 18);
an = psi * (0.01 * (10 - V)) ./ (exp(0.1 * (10 - V)) - 1);
bn = psi * 0.125 * exp(-V / 80);
ah = psi * 0.07 * exp(-V / 20);
bh = psi * 1 ./ (exp(0.1 * (30 - V)) + 1);

dx(count + 1:2 * count) = -(am + bm) .* m + am;
dx(2 * count + 1:3 * count) = -(an + bn) .* n + an;
dx(3 * count + 1:4 * count) = -(ah + bh) .* h + ah;