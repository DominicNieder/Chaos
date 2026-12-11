# =================================================
#               PARAMETERS
# =================================================

Ll = 1.0
Lr = pi/exp(1)

L = (;l = Ll, r = Lr)
C  = 1.0

n_max = 100
Nl    = 20 * n_max
Nr    = 20 * n_max

eps   = 1e-15

block_size = 50


# =================================================
#                   GRID
# =================================================

x_l = range(-L.l, 0.0, Nl)
x_r = range(0.0, L.r, Nr)

dx_l = abs(step(x_l))
dx_r = abs(step(x_r))



# =================================================
#                   Basis funktion
# =================================================

n = 1:n_max

# Columns are eigenstates and rows are grid points.
psiL = sqrt(2.0/L.l) .* sin.((pi/L.l) .* (x_l .+ L.l) .* transpose(n))
psiR = sqrt(2.0/L.r) .* sin.((pi/L.r) .* x_r .* transpose(n))
