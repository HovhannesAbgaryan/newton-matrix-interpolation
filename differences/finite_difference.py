import sympy as sp

def build_forward_difference_table(matrices):
    # region Summary
    """
    Build the forward difference table for a sequence of SymPy matrices.

    Parameters
    ----------
    matrices : list[Matrix]
        List of matrices [A(t0), A(t1), ..., A(tn)].

    Returns
    -------
    list[list[Matrix]]
        Forward difference table.

        table[0] = [A0, A1, ..., An]                 (Δ⁰)
        table[1] = [ΔA0, ΔA1, ..., ΔA(n-1)]          (Δ¹)
        table[2] = [Δ²A0, Δ²A1, ...]
        ...
        table[n] = [ΔⁿA0]
    """
    # endregion Summary

    # region Body

    if len(matrices) == 0:
        raise ValueError("A_matrices must not be empty.")

    # Optional consistency check
    rows, cols = matrices[0].shape
    for A in matrices:
        if not isinstance(A, sp.Matrix):
            raise TypeError("All elements of A_matrices must be SymPy Matrix objects.")
        if A.shape != (rows, cols):
            raise ValueError("All matrices must have the same dimensions.")

    # Δ⁰
    difference_table = [matrices.copy()]

    # Compute Δ¹, Δ², ..., Δⁿ
    while len(difference_table[-1]) > 1:
        previous = difference_table[-1]
        current = []

        for i in range(len(previous) - 1):
            current.append(previous[i + 1] - previous[i])

        difference_table.append(current)

    return difference_table

    # endregion Body