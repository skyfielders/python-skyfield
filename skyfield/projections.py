
from numpy import hypot
from .functions import length_of

def _derive_stereographic():
    """Compute the formulae to cut-and-paste into the routine below."""
    from sympy import symbols, atan2, acos, rot_axis1, rot_axis3, Matrix
    x_c, y_c, z_c, x, y, z = symbols('x_c y_c z_c x y z')

    # The angles we'll need to rotate through.
    around_z = atan2(x_c, y_c)
    around_x = acos(-z_c)

    # Apply rotations to produce an "o" = output vector.
    v = Matrix([x, y, z])
    xo, yo, zo = rot_axis1(around_x) * rot_axis3(-around_z) * v

    # Which we then use the stereographic projection to produce the
    # final "p" = plotting coordinates.
    xp = xo / (1 - zo)
    yp = yo / (1 - zo)

    return xp, yp

def _optimize(expressions):
    from sympy import cse, numbered_symbols
    commons, outputs = cse(
        expressions,
        numbered_symbols('t'),
        optimizations='basic',
    )
    for symbol, expr in commons:
        print(symbol, '=', expr)
    print()
    for expr in outputs:
        print(expr)

def build_stereographic_projection(center):
    """Compute *x* and *y* coordinates at which to plot the positions."""

    # TODO: Computing the center should really be done using
    # optimization, as in:
    # https://math.stackexchange.com/questions/409217/
    p = center.xyz.au
    u = p / length_of(p)
    if len(u.shape) > 1:
        c = u.mean(axis=1)
        c = c / length_of(c)
    else:
        c = u
    x_c, y_c, z_c = c
    horizontal = hypot(x_c, y_c)
    if horizontal:
        cos_lon, sin_lon = x_c / horizontal, y_c / horizontal
    else:
        # At either pole choose the orientation approached at longitude zero.
        cos_lon, sin_lon = 1.0, 0.0

    def project(position):
        p = position.xyz.au
        u = p / length_of(p)
        x, y, z = u
        scale = 1 / (1 + x*x_c + y*y_c + z*z_c)
        east = y*cos_lon - x*sin_lon
        north = z*horizontal - z_c*(x*cos_lon + y*sin_lon)
        return -east*scale, north*scale

    return project
