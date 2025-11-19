import math

class RootFindingMethods:
    """Collection of numerical methods for finding roots of equations"""
    
    @staticmethod
    def parse_function(expr, x_val):
        """Safely evaluate mathematical expression"""
        try:
            # Replace common math functions
            expr = expr.replace('^', '**')
            # Create safe namespace with math functions
            safe_dict = {
                'x': x_val,
                'sin': math.sin,
                'cos': math.cos,
                'tan': math.tan,
                'exp': math.exp,
                'log': math.log,
                'sqrt': math.sqrt,
                'pi': math.pi,
                'e': math.e
            }
            return eval(expr, {"__builtins__": {}}, safe_dict)
        except Exception as e:
            print(f"Error evaluating function: {e}")
            return None
    
    @staticmethod
    def derivative(func_str, x_val, h=1e-7):
        """Numerical derivative using central difference"""
        f_plus = RootFindingMethods.parse_function(func_str, x_val + h)
        f_minus = RootFindingMethods.parse_function(func_str, x_val - h)
        return (f_plus - f_minus) / (2 * h)
    
    @staticmethod
    def bisection(func_str, a, b, tol, max_iter):
        """Bisection Method"""
        print("\n" + "="*70)
        print("BISECTION METHOD")
        print("="*70)
        print(f"{'Iter':<6} {'a':<12} {'b':<12} {'c':<12} {'f(c)':<12} {'Error':<12}")
        print("-"*70)
        
        fa = RootFindingMethods.parse_function(func_str, a)
        fb = RootFindingMethods.parse_function(func_str, b)
        
        if fa * fb > 0:
            print("Error: f(a) and f(b) must have opposite signs")
            return None
        
        c_old = a
        for i in range(1, max_iter + 1):
            c = (a + b) / 2
            fc = RootFindingMethods.parse_function(func_str, c)
            error = abs(c - c_old) if i > 1 else abs(b - a)
            
            print(f"{i:<6} {a:<12.6f} {b:<12.6f} {c:<12.6f} {fc:<12.6e} {error:<12.6e}")
            
            if abs(fc) < tol or error < tol:
                print("-"*70)
                print(f"Root found: {c:.8f}")
                print(f"Final error: {error:.8e}")
                print(f"Iterations: {i}")
                return c
            
            if fa * fc < 0:
                b = c
                fb = fc
            else:
                a = c
                fa = fc
            
            c_old = c
        
        print("-"*70)
        print(f"Maximum iterations reached. Approximate root: {c:.8f}")
        return c
    
    @staticmethod
    def regula_falsi(func_str, a, b, tol, max_iter):
        """Regula Falsi (False Position) Method"""
        print("\n" + "="*70)
        print("REGULA FALSI METHOD")
        print("="*70)
        print(f"{'Iter':<6} {'a':<12} {'b':<12} {'c':<12} {'f(c)':<12} {'Error':<12}")
        print("-"*70)
        
        fa = RootFindingMethods.parse_function(func_str, a)
        fb = RootFindingMethods.parse_function(func_str, b)
        
        if fa * fb > 0:
            print("Error: f(a) and f(b) must have opposite signs")
            return None
        
        c_old = a
        for i in range(1, max_iter + 1):
            fa = RootFindingMethods.parse_function(func_str, a)
            fb = RootFindingMethods.parse_function(func_str, b)
            
            c = b - (fb * (b - a)) / (fb - fa)
            fc = RootFindingMethods.parse_function(func_str, c)
            error = abs(c - c_old)
            
            print(f"{i:<6} {a:<12.6f} {b:<12.6f} {c:<12.6f} {fc:<12.6e} {error:<12.6e}")
            
            if abs(fc) < tol or error < tol:
                print("-"*70)
                print(f"Root found: {c:.8f}")
                print(f"Final error: {error:.8e}")
                print(f"Iterations: {i}")
                return c
            
            if fa * fc < 0:
                b = c
            else:
                a = c
            
            c_old = c
        
        print("-"*70)
        print(f"Maximum iterations reached. Approximate root: {c:.8f}")
        return c
    
    @staticmethod
    def secant(func_str, x0, x1, tol, max_iter):
        """Secant Method"""
        print("\n" + "="*70)
        print("SECANT METHOD")
        print("="*70)
        print(f"{'Iter':<6} {'x(n-1)':<14} {'x(n)':<14} {'f(x(n))':<14} {'Error':<12}")
        print("-"*70)
        
        for i in range(1, max_iter + 1):
            fx0 = RootFindingMethods.parse_function(func_str, x0)
            fx1 = RootFindingMethods.parse_function(func_str, x1)
            
            if abs(fx1 - fx0) < 1e-12:
                print("Error: Division by zero in secant method")
                return None
            
            x2 = x1 - fx1 * (x1 - x0) / (fx1 - fx0)
            fx2 = RootFindingMethods.parse_function(func_str, x2)
            error = abs(x2 - x1)
            
            print(f"{i:<6} {x0:<14.6f} {x1:<14.6f} {fx1:<14.6e} {error:<12.6e}")
            
            if abs(fx2) < tol or error < tol:
                print("-"*70)
                print(f"Root found: {x2:.8f}")
                print(f"Final error: {error:.8e}")
                print(f"Iterations: {i}")
                return x2
            
            x0, x1 = x1, x2
        
        print("-"*70)
        print(f"Maximum iterations reached. Approximate root: {x2:.8f}")
        return x2
    
    @staticmethod
    def newton_raphson(func_str, x0, tol, max_iter):
        """Newton-Raphson Method"""
        print("\n" + "="*70)
        print("NEWTON-RAPHSON METHOD")
        print("="*70)
        print(f"{'Iter':<6} {'x(n)':<14} {'f(x(n))':<14} {'f\'(x(n))':<14} {'Error':<12}")
        print("-"*70)
        
        x = x0
        for i in range(1, max_iter + 1):
            fx = RootFindingMethods.parse_function(func_str, x)
            fpx = RootFindingMethods.derivative(func_str, x)
            
            if abs(fpx) < 1e-12:
                print("Error: Derivative too close to zero")
                return None
            
            x_new = x - fx / fpx
            error = abs(x_new - x)
            
            print(f"{i:<6} {x:<14.6f} {fx:<14.6e} {fpx:<14.6e} {error:<12.6e}")
            
            if abs(fx) < tol or error < tol:
                print("-"*70)
                print(f"Root found: {x_new:.8f}")
                print(f"Final error: {error:.8e}")
                print(f"Iterations: {i}")
                return x_new
            
            x = x_new
        
        print("-"*70)
        print(f"Maximum iterations reached. Approximate root: {x:.8f}")
        return x
    
    @staticmethod
    def fixed_point(g_str, x0, tol, max_iter):
        """Fixed Point Iteration Method"""
        print("\n" + "="*70)
        print("FIXED POINT ITERATION METHOD")
        print("="*70)
        print(f"{'Iter':<6} {'x(n)':<14} {'g(x(n))':<14} {'Error':<12}")
        print("-"*70)
        
        x = x0
        for i in range(1, max_iter + 1):
            gx = RootFindingMethods.parse_function(g_str, x)
            error = abs(gx - x)
            
            print(f"{i:<6} {x:<14.6f} {gx:<14.6f} {error:<12.6e}")
            
            if error < tol:
                print("-"*70)
                print(f"Root found: {gx:.8f}")
                print(f"Final error: {error:.8e}")
                print(f"Iterations: {i}")
                return gx
            
            x = gx
        
        print("-"*70)
        print(f"Maximum iterations reached. Approximate root: {x:.8f}")
        return x
    
    @staticmethod
    def modified_secant(func_str, x0, delta, tol, max_iter):
        """Modified Secant Method"""
        print("\n" + "="*70)
        print("MODIFIED SECANT METHOD")
        print("="*70)
        print(f"{'Iter':<6} {'x(n)':<14} {'f(x(n))':<14} {'Error':<12}")
        print("-"*70)
        
        x = x0
        for i in range(1, max_iter + 1):
            fx = RootFindingMethods.parse_function(func_str, x)
            fx_delta = RootFindingMethods.parse_function(func_str, x + delta * x)
            
            denominator = (fx_delta - fx) / (delta * x)
            if abs(denominator) < 1e-12:
                print("Error: Division by zero in modified secant method")
                return None
            
            x_new = x - fx / denominator
            error = abs(x_new - x)
            
            print(f"{i:<6} {x:<14.6f} {fx:<14.6e} {error:<12.6e}")
            
            if abs(fx) < tol or error < tol:
                print("-"*70)
                print(f"Root found: {x_new:.8f}")
                print(f"Final error: {error:.8e}")
                print(f"Iterations: {i}")
                return x_new
            
            x = x_new
        
        print("-"*70)
        print(f"Maximum iterations reached. Approximate root: {x:.8f}")
        return x


def main():
    print("="*70)
    print(" ZERO OF FUNCTIONS (ZOF) SOLVER - CLI APPLICATION")
    print("="*70)
    print("\nNumerical Methods Available:")
    print("1. Bisection Method")
    print("2. Regula Falsi (False Position) Method")
    print("3. Secant Method")
    print("4. Newton-Raphson Method")
    print("5. Fixed Point Iteration Method")
    print("6. Modified Secant Method")
    print("0. Exit")
    
    while True:
        try:
            choice = int(input("\nSelect method (0-6): "))
            
            if choice == 0:
                print("Exiting program. Goodbye!")
                break
            
            if choice not in range(1, 7):
                print("Invalid choice. Please select 0-6.")
                continue
            
            # Common inputs
            func_str = input("Enter function f(x) (use 'x' as variable, e.g., x**3 - x - 2): ")
            tol = float(input("Enter tolerance (e.g., 1e-6): "))
            max_iter = int(input("Enter maximum iterations: "))
            
            methods = RootFindingMethods()
            
            if choice == 1:
                a = float(input("Enter initial point a: "))
                b = float(input("Enter initial point b: "))
                methods.bisection(func_str, a, b, tol, max_iter)
            
            elif choice == 2:
                a = float(input("Enter initial point a: "))
                b = float(input("Enter initial point b: "))
                methods.regula_falsi(func_str, a, b, tol, max_iter)
            
            elif choice == 3:
                x0 = float(input("Enter first initial guess x0: "))
                x1 = float(input("Enter second initial guess x1: "))
                methods.secant(func_str, x0, x1, tol, max_iter)
            
            elif choice == 4:
                x0 = float(input("Enter initial guess x0: "))
                methods.newton_raphson(func_str, x0, tol, max_iter)
            
            elif choice == 5:
                print("Note: Enter the iteration function g(x) where x = g(x)")
                g_str = input("Enter g(x) (e.g., for x = sqrt(x+2), enter sqrt(x+2)): ")
                x0 = float(input("Enter initial guess x0: "))
                methods.fixed_point(g_str, x0, tol, max_iter)
            
            elif choice == 6:
                x0 = float(input("Enter initial guess x0: "))
                delta = float(input("Enter delta value (e.g., 0.01): "))
                methods.modified_secant(func_str, x0, delta, tol, max_iter)
            
        except ValueError:
            print("Invalid input. Please enter valid numbers.")
        except Exception as e:
            print(f"An error occurred: {e}")


if __name__ == "__main__":
    main()