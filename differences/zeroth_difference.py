import sympy as sp

def build_zeroth_difference_table(matrices, parameter_values):
    # region Summary
    """
    Build the generalized difference table for a sequence of SymPy matrices.

    The coefficients are defined by

        A_{i,...,i+k}
            = Δ^k A_i / (t_{i+k} - t_i),

    where

        Δ^k A_i
            = Σ_{j=0}^{k} (-1)^(k-j) * C(k,j) * A_{i+j}.

    Unlike classical divided differences, every coefficient is computed
    directly from the original matrices (0th-order row), not recursively.

    Parameters
    ----------
    matrices : list[Matrix]
        [A0, A1, ..., An]

    parameter_values : list
        [t0, t1, ..., tn]

    Returns
    -------
    list[list[Matrix]]
        Generalized difference table.

        table[0] = [A0, A1, ..., An]
        table[1] = [A0,1, A1,2, ...]
        table[2] = [A0,1,2, A1,2,3, ...]
        ...
    """
    # endregion Summary

    # region Body

    if len(matrices) == 0:
        raise ValueError("A_matrices must not be empty.")

    if len(matrices) != len(parameter_values):
        raise ValueError("A_matrices and t_values must have the same length.")

    # Check matrix dimensions
    rows, cols = matrices[0].shape
    for A in matrices:
        if not isinstance(A, sp.Matrix):
            raise TypeError("All elements of A_matrices must be SymPy Matrix objects.")
        if A.shape != (rows, cols):
            raise ValueError("All matrices must have the same dimensions.")

    # Check interpolation nodes
    if len(set(parameter_values)) != len(parameter_values):
        raise ValueError("Interpolation nodes must be distinct.")

    # 0th-order coefficients
    table = [matrices.copy()]

    n = len(matrices)

    # Higher-order coefficients
    for order in range(1, n):

        current = []

        for i in range(n - order):

            # Start with a zero matrix
            numerator = matrices[0].zeros(rows, cols)

            # Compute Δ^order A_i directly from the original matrices
            for j in range(order + 1):

                coefficient = (-1) ** (order - j) * sp.binomial(order, j)

                numerator += coefficient * matrices[i + j]

            denominator = parameter_values[i + order] - parameter_values[i]

            current.append(numerator / denominator)

        table.append(current)

    return table

    # endregion Body