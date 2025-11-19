from flask import Flask, render_template, request, jsonify
import math

app = Flask(__name__)

class RootFindingMethods:
    """Collection of numerical methods for finding roots of equations"""
    
    @staticmethod
    def parse_function(expr, x_val):
        """Safely evaluate mathematical expression"""
        try:
            expr = expr.replace('^', '**')
            safe_dict = {
                'x': x_val,
                'sin': math.sin,
                'cos': math.cos,
                'tan': math.tan,
                'exp': math.exp,
                'log': math.log,
                'sqrt': math.sqrt,
                'pi': math.pi,
                'e': math.e,
                'abs': abs
            }
            return eval(expr, {"__builtins__": {}}, safe_dict)
        except Exception as e:
            raise ValueError(f"Error evaluating function: {e}")
    
    @staticmethod
    def derivative(func_str, x_val, h=1e-7):
        """Numerical derivative using central difference"""
        f_plus = RootFindingMethods.parse_function(func_str, x_val + h)
        f_minus = RootFindingMethods.parse_function(func_str, x_val - h)
        return (f_plus - f_minus) / (2 * h)
    
    @staticmethod
    def bisection(func_str, a, b, tol, max_iter):
        """Bisection Method"""
        iterations = []
        
        fa = RootFindingMethods.parse_function(func_str, a)
        fb = RootFindingMethods.parse_function(func_str, b)
        
        if fa * fb > 0:
            return {"error": "f(a) and f(b) must have opposite signs"}
        
        c_old = a
        for i in range(1, max_iter + 1):
            c = (a + b) / 2
            fc = RootFindingMethods.parse_function(func_str, c)
            error = abs(c - c_old) if i > 1 else abs(b - a)
            
            iterations.append({
                "iteration": i,
                "a": round(a, 8),
                "b": round(b, 8),
                "c": round(c, 8),
                "fc": f"{fc:.6e}",
                "error": f"{error:.6e}"
            })
            
            if abs(fc) < tol or error < tol:
                return {
                    "root": round(c, 8),
                    "final_error": f"{error:.6e}",
                    "iterations_count": i,
                    "iterations": iterations
                }
            
            if fa * fc < 0:
                b = c
                fb = fc
            else:
                a = c
                fa = fc
            
            c_old = c
        
        return {
            "root": round(c, 8),
            "final_error": f"{error:.6e}",
            "iterations_count": max_iter,
            "iterations": iterations,
            "note": "Maximum iterations reached"
        }
    
    @staticmethod
    def regula_falsi(func_str, a, b, tol, max_iter):
        """Regula Falsi Method"""
        iterations = []
        
        fa = RootFindingMethods.parse_function(func_str, a)
        fb = RootFindingMethods.parse_function(func_str, b)
        
        if fa * fb > 0:
            return {"error": "f(a) and f(b) must have opposite signs"}
        
        c_old = a
        for i in range(1, max_iter + 1):
            fa = RootFindingMethods.parse_function(func_str, a)
            fb = RootFindingMethods.parse_function(func_str, b)
            
            c = b - (fb * (b - a)) / (fb - fa)
            fc = RootFindingMethods.parse_function(func_str, c)
            error = abs(c - c_old)
            
            iterations.append({
                "iteration": i,
                "a": round(a, 8),
                "b": round(b, 8),
                "c": round(c, 8),
                "fc": f"{fc:.6e}",
                "error": f"{error:.6e}"
            })
            
            if abs(fc) < tol or error < tol:
                return {
                    "root": round(c, 8),
                    "final_error": f"{error:.6e}",
                    "iterations_count": i,
                    "iterations": iterations
                }
            
            if fa * fc < 0:
                b = c
            else:
                a = c
            
            c_old = c
        
        return {
            "root": round(c, 8),
            "final_error": f"{error:.6e}",
            "iterations_count": max_iter,
            "iterations": iterations,
            "note": "Maximum iterations reached"
        }
    
    @staticmethod
    def secant(func_str, x0, x1, tol, max_iter):
        """Secant Method"""
        iterations = []
        
        for i in range(1, max_iter + 1):
            fx0 = RootFindingMethods.parse_function(func_str, x0)
            fx1 = RootFindingMethods.parse_function(func_str, x1)
            
            if abs(fx1 - fx0) < 1e-12:
                return {"error": "Division by zero in secant method"}
            
            x2 = x1 - fx1 * (x1 - x0) / (fx1 - fx0)
            fx2 = RootFindingMethods.parse_function(func_str, x2)
            error = abs(x2 - x1)
            
            iterations.append({
                "iteration": i,
                "x0": round(x0, 8),
                "x1": round(x1, 8),
                "fx1": f"{fx1:.6e}",
                "error": f"{error:.6e}"
            })
            
            if abs(fx2) < tol or error < tol:
                return {
                    "root": round(x2, 8),
                    "final_error": f"{error:.6e}",
                    "iterations_count": i,
                    "iterations": iterations
                }
            
            x0, x1 = x1, x2
        
        return {
            "root": round(x2, 8),
            "final_error": f"{error:.6e}",
            "iterations_count": max_iter,
            "iterations": iterations,
            "note": "Maximum iterations reached"
        }
    
    @staticmethod
    def newton_raphson(func_str, x0, tol, max_iter):
        """Newton-Raphson Method"""
        iterations = []
        
        x = x0
        for i in range(1, max_iter + 1):
            fx = RootFindingMethods.parse_function(func_str, x)
            fpx = RootFindingMethods.derivative(func_str, x)
            
            if abs(fpx) < 1e-12:
                return {"error": "Derivative too close to zero"}
            
            x_new = x - fx / fpx
            error = abs(x_new - x)
            
            iterations.append({
                "iteration": i,
                "x": round(x, 8),
                "fx": f"{fx:.6e}",
                "fpx": f"{fpx:.6e}",
                "error": f"{error:.6e}"
            })
            
            if abs(fx) < tol or error < tol:
                return {
                    "root": round(x_new, 8),
                    "final_error": f"{error:.6e}",
                    "iterations_count": i,
                    "iterations": iterations
                }
            
            x = x_new
        
        return {
            "root": round(x, 8),
            "final_error": f"{error:.6e}",
            "iterations_count": max_iter,
            "iterations": iterations,
            "note": "Maximum iterations reached"
        }
    
    @staticmethod
    def fixed_point(g_str, x0, tol, max_iter):
        """Fixed Point Iteration Method"""
        iterations = []
        
        x = x0
        for i in range(1, max_iter + 1):
            gx = RootFindingMethods.parse_function(g_str, x)
            error = abs(gx - x)
            
            iterations.append({
                "iteration": i,
                "x": round(x, 8),
                "gx": round(gx, 8),
                "error": f"{error:.6e}"
            })
            
            if error < tol:
                return {
                    "root": round(gx, 8),
                    "final_error": f"{error:.6e}",
                    "iterations_count": i,
                    "iterations": iterations
                }
            
            x = gx
        
        return {
            "root": round(x, 8),
            "final_error": f"{error:.6e}",
            "iterations_count": max_iter,
            "iterations": iterations,
            "note": "Maximum iterations reached"
        }
    
    @staticmethod
    def modified_secant(func_str, x0, delta, tol, max_iter):
        """Modified Secant Method"""
        iterations = []
        
        x = x0
        for i in range(1, max_iter + 1):
            fx = RootFindingMethods.parse_function(func_str, x)
            fx_delta = RootFindingMethods.parse_function(func_str, x + delta * x)
            
            denominator = (fx_delta - fx) / (delta * x)
            if abs(denominator) < 1e-12:
                return {"error": "Division by zero in modified secant method"}
            
            x_new = x - fx / denominator
            error = abs(x_new - x)
            
            iterations.append({
                "iteration": i,
                "x": round(x, 8),
                "fx": f"{fx:.6e}",
                "error": f"{error:.6e}"
            })
            
            if abs(fx) < tol or error < tol:
                return {
                    "root": round(x_new, 8),
                    "final_error": f"{error:.6e}",
                    "iterations_count": i,
                    "iterations": iterations
                }
            
            x = x_new
        
        return {
            "root": round(x, 8),
            "final_error": f"{error:.6e}",
            "iterations_count": max_iter,
            "iterations": iterations,
            "note": "Maximum iterations reached"
        }


@app.route('/')
def index():
    return render_template('index.html')


@app.route('/solve', methods=['POST'])
def solve():
    try:
        data = request.json
        method = data.get('method')
        func_str = data.get('function')
        tol = float(data.get('tolerance'))
        max_iter = int(data.get('max_iterations'))
        
        methods = RootFindingMethods()
        
        if method == 'bisection':
            a = float(data.get('a'))
            b = float(data.get('b'))
            result = methods.bisection(func_str, a, b, tol, max_iter)
        
        elif method == 'regula_falsi':
            a = float(data.get('a'))
            b = float(data.get('b'))
            result = methods.regula_falsi(func_str, a, b, tol, max_iter)
        
        elif method == 'secant':
            x0 = float(data.get('x0'))
            x1 = float(data.get('x1'))
            result = methods.secant(func_str, x0, x1, tol, max_iter)
        
        elif method == 'newton_raphson':
            x0 = float(data.get('x0'))
            result = methods.newton_raphson(func_str, x0, tol, max_iter)
        
        elif method == 'fixed_point':
            g_str = data.get('g_function')
            x0 = float(data.get('x0'))
            result = methods.fixed_point(g_str, x0, tol, max_iter)
        
        elif method == 'modified_secant':
            x0 = float(data.get('x0'))
            delta = float(data.get('delta'))
            result = methods.modified_secant(func_str, x0, delta, tol, max_iter)
        
        else:
            return jsonify({"error": "Invalid method selected"}), 400
        
        return jsonify(result)
    
    except Exception as e:
        return jsonify({"error": str(e)}), 500


if __name__ == '__main__':
    app.run(debug=True, host='0.0.0.0', port=5000)