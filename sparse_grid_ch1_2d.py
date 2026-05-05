import numpy as np
from scipy.interpolate import griddata
import math


def chebyshev_gl_grid_1d(level: int) -> np.ndarray:
    """
    Generate 1D Chebyshev-Gauss-Lobatto grid at level i.
    Grid points: x_j^i = cos(j*pi / 2^i) for j = 0, 1, ..., 2^i
    """
    n = 2**level
    j = np.arange(n + 1)
    return np.cos(j * np.pi / n)


def smolyak_indices_2d(q: int, d: int = 2):
    """
    Generate all Smolyak index pairs (i1, i2) for 2D with max level q.
    Constraint: d <= |i|_1 <= q, where |i|_1 = i1 + i2
    """
    indices = []
    for level_sum in range(d, q + 1):
        for i1 in range(1, level_sum):
            i2 = level_sum - i1
            if i2 >= 1:
                indices.append((i1, i2))
    return indices


def sparse_grid_2d(q: int) -> np.ndarray:
    """
    Generate 2D sparse grid points using Smolyak's algorithm with CH1.
    Returns array of shape (n_points, 2) containing all sparse grid points.
    """
    indices = smolyak_indices_2d(q, d=2)
    points_set = set()
    
    for i1, i2 in indices:
        grid1 = chebyshev_gl_grid_1d(i1)
        grid2 = chebyshev_gl_grid_1d(i2)
        for x1 in grid1:
            for x2 in grid2:
                points_set.add((x1, x2))
    
    points = np.array(list(points_set))
    return points


def sparse_grid_interpolate_2d(f, q: int):
    """
    Compute sparse grid interpolation of function f in 2D using CH1.
    
    Args:
        f: Callable, function f(x1, x2) or f([x1, x2])
        q: int, maximum level parameter
    
    Returns:
        interpolant: Function that evaluates the interpolation at any point
    """
    # Generate sparse grid points
    points = sparse_grid_2d(q)
    
    # Evaluate f at all sparse grid points
    values = np.array([f(p[0], p[1]) if callable(f) else f(p) for p in points])
    
    # Create interpolation function
    def interpolant(x1, x2=None):
        """Evaluate interpolation at (x1, x2) or at point [x1, x2]"""
        if x2 is None:
            # x1 is a point [x1, x2]
            x = np.atleast_2d(x1)
        else:
            # x1, x2 are separate coordinates
            x = np.atleast_2d([x1, x2])
        
        # Use nearest-neighbor / linear interpolation via griddata
        result = griddata(points, values, x, method='linear')
        
        if len(result) == 1:
            return float(result[0])
        return result
    
    return interpolant, points, values


# Example usage
if __name__ == "__main__":
    # Define a test function
    def f(x1, x2):
        return np.sin(np.pi * x1) * np.cos(np.pi * x2)
    
    q = 4
    interpolant, grid_points, grid_values = sparse_grid_interpolate_2d(f, q)
    
    print(f"Sparse grid (q={q}) has {len(grid_points)} points")
    print(f"Sample grid points:\n{grid_points[:5]}")
    
    # Test interpolation
    test_point = (0.5, 0.3)
    exact = f(*test_point)
    approx = interpolant(*test_point)
    print(f"\nAt x = {test_point}:")
    print(f"  Exact:      {exact:.6f}")
    print(f"  Approx:     {approx:.6f}")
    print(f"  Error:      {abs(exact - approx):.6e}")
