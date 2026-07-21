import sympy as sp
import differences.finite_difference as finite_diff
import differences.divided_difference as divided_diff
import differences.zeroth_difference as zeroth_diff

def newton_interpolation_polynomial(coefficients_table, parameter_values, symbol, start_index=0):
    # region Summary
    """
    Construct a matrix-valued Newton interpolation polynomial.

    Parameters
    ----------
    coefficients_table : list[list[Matrix]]
        Coefficients table returned by: - finite difference (for equally spaced isolated nodes),
                                        - divided difference (for unequally spaced isolated nodes),
                                        - zeroth difference (for unequally spaced isolated nodes using only 0th list).

    parameter_values : list
        Interpolation nodes [t0, t1, ..., tn].

    symbol : sympy.Symbol
        Interpolation variable.

    start_index : int, optional
        Starting node (0 <= start_index <= n).

        start_index = 0  -> A0, ΔA0, Δ²A0, ...
        start_index = 1  -> A1, ΔA1, Δ²A1, ...
        etc.

    Returns
    -------
    sympy.Matrix
        Matrix-valued interpolation polynomial.
    """
    # endregion Summary

    # region Body

    n = len(parameter_values)

    if len(coefficients_table[0]) != n:
        raise ValueError("difference_table and t_values are inconsistent.")

    if not (0 <= start_index < n):
        raise ValueError("Invalid start_index.")

    polynomial = sp.Integer(0) * coefficients_table[0][0]
    basis = sp.Integer(1)

    max_order = n - start_index

    for k in range(max_order):

        coefficient = coefficients_table[k][start_index]

        polynomial += coefficient * basis

        if start_index + k < n - 1:
            basis *= (symbol - parameter_values[start_index + k])

    return polynomial.expand()

    # endregion Body

# region Main()

# region Matrix Sizes

print("Enter mxe matrix sizes")

while True:
    m = int(input("m = "))
    if m > 1:
        break

while True:
    e = int(input("e = "))
    if e > 1:
        break

print(f"Matrix sizes are: m = {m}, e = {e}")

# endregion Matrix Sizes

# region Matrix Elements

t = sp.symbols('t', real=True)

A_t = sp.Matrix()
print("Enter elements of A(t) matrix:")
for i in range(m):
    row = [sp.parse_expr(element, local_dict=dict(t=t))
           for element in input().split()]
    A_t = A_t.row_insert(i, sp.Matrix([row]))

# endregion Matrix Elements

# t0 = float(input("t0 = "))
# h = float(input("h = "))
# n = int(input("n = "))

# for i in range(1, n + 1):
#     x = t_values[i - 1] + i*h
#     t_values.append(x)
# print(t_values)

# Equally spaced isolated nodes
interpolation_nodes = [0, 1, 2, 3]
print(f"Equally spaced isolated nodes: {interpolation_nodes}")

# Unequally spaced isolated nodes
# interpolation_nodes = [0, 1.5, 2.5, 3]
# print(f"Unequally spaced isolated nodes: {interpolation_nodes}")

A_matrices = []
for i in range(len(interpolation_nodes)):
    A_matrices.append(A_t.subs(t, interpolation_nodes[i]))

A_pseudo_inverses = []
for i in range(len(A_matrices)):
    A_pseudo_inverses.append(A_matrices[i].pinv().expand())

# Equally spaced isolated nodes
coefficients_table = finite_diff.build_forward_difference_table(A_pseudo_inverses)

# Unequally spaced isolated nodes
# coefficients_table = divided_diff.build_divided_difference_table(A_pseudo_inverses, interpolation_nodes)

# Unequally spaced isolated nodes using only 0th list
# coefficients_table = zeroth_diff.build_zeroth_difference_table(A_pseudo_inverses, interpolation_nodes)

for i in range(len(coefficients_table)):
    print(f"n = {i}")
    print(coefficients_table[i])
    print("----------------------------------------------------------------")

while True:
    start_index = int(input("Enter start index of Newton interpolation polynomial: "))
    if 0 <= start_index < len(interpolation_nodes):
        break

generalized_inverse = newton_interpolation_polynomial(coefficients_table, interpolation_nodes, t, start_index=start_index)
print(f"A+(t) = {generalized_inverse}")

# endregion Main()
