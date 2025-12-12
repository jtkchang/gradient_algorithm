syms V1 V2 V3 V4 V5 m1 m2 m3 m4 m5 n1 n2 n3 n4 n5 h1 h2 h3 h4 h5
x = [V1 V2 V3 V4 V5 m1 m2 m3 m4 m5 n1 n2 n3 n4 n5 h1 h2 h3 h4 h5];

V = x(1:5);
m = x(6:10);
n = x(11:15);
h = x(16:20);
u = 0; psi = 1;

alpha = 0.01;
count = 5;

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

sym dfs

for i = 1:20
    for j = 1:20
        dfs(i, j) = diff(dx(i), x(j));
    end
end