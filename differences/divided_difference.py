import sympy as sp

def build_divided_difference_table(matrices, parameter_values):
    # region Summary
    """
    Build the divided difference table for a sequence of SymPy matrices.

    Parameters
    ----------
    matrices : list[Matrix]
        List of matrices [A(t0), A(t1), ..., A(tn)].

    parameter_values : list
        List of interpolation nodes [t0, t1, ..., tn].
        The nodes must be distinct.

    Returns
    -------
    list[list[Matrix]]
        Divided difference table.

        table[0] = [A(t0), A(t1), ..., A(tn)]
        table[1] = [A(t0,t1), A(t1,t2), ...]
        table[2] = [A(t0,t1,t2), ...]
        ...
        table[n] = [A(t0,...,tn)]
    """
    # endregion Summary

    # region Body

    if len(matrices) == 0:
        raise ValueError("A_matrices must not be empty.")

    if len(matrices) != len(parameter_values):
        raise ValueError("A_matrices and t_values must have the same length.")

    # Check matrix dimensions
    rows, cols = matrices[0].shape
    for m in matrices:
        if not isinstance(m, sp.Matrix):
            raise TypeError("All elements of A_matrices must be SymPy Matrix objects.")
        if m.shape != (rows, cols):
            raise ValueError("All matrices must have the same dimensions.")

    # Check interpolation nodes
    if len(set(parameter_values)) != len(parameter_values):
        raise ValueError("Interpolation nodes must be distinct.")

    # Zeroth-order divided differences
    difference_table = [matrices.copy()]

    # Compute first-, second-, ..., nth-order divided differences
    for order in range(1, len(matrices)):

        previous = difference_table[-1]
        current = []

        for i in range(len(previous) - 1):

            denominator = parameter_values[i + order] - parameter_values[i]

            current.append((previous[i + 1] - previous[i]) / denominator)

        difference_table.append(current)

    return difference_table

    # endregion Body