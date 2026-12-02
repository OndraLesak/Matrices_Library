from sys import stdin
from typing import Self

factorial_cache = {0: 1, 1: 1}

def factorial(n: int) -> int:
    if n < 0:
        raise ValueError("Factorial is not defined for negative numbers")
    
    if n not in factorial_cache:
        factorial_cache[n] = n * factorial(n - 1)

    return factorial_cache[n]

class VectorSpan: # this class will help us when we will be dealing with solutions of equation systems, images of matrices...
    def __init__(self, particular: list[float], generators: list[list[float]]) -> None:
        self.particular = particular
        self.generators = generators

    def __repr__(self) -> str:
        return f"{{{self.particular} + span({self.generators})}}"
class Matrix:
    def __init__(self, values: list[list[float]]) -> None:
        self.values = values
        self.row_swaps = 0 #this will help us, when we define a function for the determinant

    @staticmethod
    def identity(n: int) -> Self:
            return Matrix([[float(1) if j == i else float(0) for j in range(n)] for i in range(n)])

    def input_matrix(self) -> Self: #receives values from the input
        print("You are welcome to input your matrix. Please do so by rows. Use ctrl + d to finish")
        matrix_list = []

        for row in stdin:
            matrix_list.append([float(x) for x in row.strip().split()])

        if not matrix_list: #the user wants to work with an empty matrix for some reason
            raise ValueError("The matrix inputed is empty")
        
        len_row = len(matrix_list[0])

        for row in matrix_list: #in this cycle we check if the provided matrix does not have for example rows of differing lenght, as this would cause problems later
            if len_row != len(row):
                raise ValueError("The matrix has irregular dimensions") #raises error if the input is not valid

        return Matrix(matrix_list)
    
    def __repr__(self) -> str:
        return "\n".join(" ".join(str(x) for x in row) for row in self.values)
    
    def matrix_type(self) -> tuple:
        return (len(self.values), len(self.values[0])) # for the number of rows we suppose that the dimensions are consistent whih has been checked during input.
    
    def __eq__(self, other: Self) -> bool:
        return self.values == other.values
    
    def __add__(self, other: Self) -> Self:
        if self.matrix_type() != other.matrix_type():
            raise ValueError("Addition of matrices with different dimensions is not defined")
        
        new_matrix = []
        dimensions = self.matrix_type()

        for row_position in range(0, dimensions[0]):
            new_row = []
            for column_position in range(0, dimensions[1]):
                new_row.append(self.values[row_position][column_position] + other.values[row_position][column_position])
            new_matrix.append(new_row)
        
        return Matrix(new_matrix)

    def __sub__(self, other: Self) -> Self:
        if self.matrix_type() != other.matrix_type():
            raise ValueError("Subtraction of matrices with different dimensions is not defined")
            
        new_matrix = []
        dimensions = self.matrix_type()
    
        for row_position in range(0, dimensions[0]):
            new_row = []
            for column_position in range(0, dimensions[1]):
                new_row.append(self.values[row_position][column_position] - other.values[row_position][column_position])
            new_matrix.append(new_row)
        
        return Matrix(new_matrix)

    def transpose(self) -> Self:
        transposed = []
        for column in range(0, self.matrix_type()[1]):
            new_row = []
            for row in self.values:
                #in the first cycle we go through column positions expressed by indeces; whereas, in this cycle we iterate over list-type elements containing row-values
                new_row.append(row[column])

            transposed.append(new_row)
        
        new_matrix = Matrix(transposed)

        return new_matrix
    
    def __mul__(self, other: Self) -> Self:
        if self.matrix_type()[1] != other.matrix_type()[0]: # firstly, we need to make sure these matrices are compatible
            raise ValueError("These matrices are not compatible")
        
        matrix_product = []

        for row_a in self.values:
            new_row_product = []
            for column_b in other.transpose().values:
                scalar_product = 0
                for a, b in zip(row_a, column_b):
                    scalar_product += a*b
                
                new_row_product.append(float(scalar_product))
            matrix_product.append(new_row_product)

        matrix_product = Matrix(matrix_product)
        
        return matrix_product
    
    def scalar_multiplication(self, scalar: float) -> Self: # instead of using a magical method for multiplication, I use custom methods for both scalar and matrix multiplication
        dimensions = self.matrix_type()
        new_matrix = []
        
        for row_position in range(0, dimensions[0]):
            new_row = []
            for column_position in range(0, dimensions[1]):
                new_row.append(self.values[row_position][column_position]*scalar)
            new_matrix.append(new_row)
        
        return Matrix(new_matrix)
    
    def elimination(self) -> Self:
        matrix_list = [row[:] for row in self.values] #this way we are not destrying the matrix given

        pivot_index = 0
        swap_count = 0

        while pivot_index < len(matrix_list) - 1:
            #the last row will contain only a pivot by necessity owing to the nature of the algorithm; this will simplify followin conditions

            if matrix_list[pivot_index][pivot_index] == 0:
                # here we make sure the pivot element is not equal to zero. Firstly, we try to find a row with a non-zero pivot and exchange those two rows.
                for swap_index in range(pivot_index + 1, len(matrix_list)):
                    if matrix_list[swap_index][pivot_index] != 0:
                        matrix_list[pivot_index], matrix_list[swap_index] = matrix_list[swap_index], matrix_list[pivot_index]
                        swap_count += 1
                        break
                else:
                    pivot_index += 1
                    continue

            pivot_row = matrix_list[pivot_index]
            pivot_element = pivot_row[pivot_index]

            #now that we made sure the pivot value is valid and will not break the algorithm, we can start subtracting.
            for lower_index in range(pivot_index + 1, len(matrix_list)):
                lower_row = matrix_list[lower_index]
                if lower_row[pivot_index] != 0:
                    factor = lower_row[pivot_index] / pivot_element
                    matrix_list[lower_index] = [lower_element - element_upper * factor for element_upper, lower_element in zip(pivot_row, lower_row)]

            pivot_index += 1

        m = Matrix(matrix_list)
        m.row_swaps = swap_count #here we add the information, how many times have we swapped rows
        return m
    
    def elimination_G(self) -> Self: #Gaussian elimination
        eliminated_matrix = self.elimination()
        eliminated_matrix_list = [row[:] for row in eliminated_matrix.values]

        for pivot_index in range(0, len(eliminated_matrix_list)):
            pivot = eliminated_matrix_list[pivot_index][pivot_index]

            if pivot != float(0):
                eliminated_matrix_list[pivot_index] = [element / pivot for element in eliminated_matrix_list[pivot_index]]
            
        return Matrix(eliminated_matrix_list)

    def elimination_J(self) -> Self: #Jordan elimination
        eliminated_matrix = self.elimination_G()
        eliminated_matrix_list = [row[:] for row in eliminated_matrix.values]

        if len(eliminated_matrix_list) < len(eliminated_matrix_list[0]):
            raise ValueError("Jordan elimination requires at most as many rows as columns")

        for pivot_index in range(0, len(eliminated_matrix_list)):
            pivot = eliminated_matrix_list[pivot_index][pivot_index]
            
            if pivot == 0: #a matrix having a zero pivot whilest being eliminated is equvalent with it being singular
                raise ValueError("Jordan elimination algorithm is not defined for singular matrices")

            for upper_index in range(pivot_index - 1, -1, -1): #at this point we will do the backwards elimination
                factor = eliminated_matrix_list[upper_index][pivot_index]
                if factor != 0:
                    eliminated_matrix_list[upper_index] = [
                        upper_elem - factor * pivot_elem
                        for upper_elem, pivot_elem in zip(
                            eliminated_matrix_list[upper_index], eliminated_matrix_list[pivot_index]
                        )
                    ]

        return Matrix(eliminated_matrix_list)    

    def det(self) -> float: #determinant
        """
            whilest defining our .elimination() method, we made sure to only use operations that do not change the determinant value.
            Except for when we switched rows; however, this is accounted for.
        """

        if self.matrix_type()[0] != self.matrix_type()[1]:
            raise ValueError("Determinant is not defined for nonsquare matrices")
        
        eliminated_matrix = self.elimination()
        eliminated_matrix_list = [row[:] for row in eliminated_matrix.values]

        determinant = 1 #this is just a placeholder value

        for pivot_index in range(0, len(eliminated_matrix_list)):
            determinant *= eliminated_matrix_list[pivot_index][pivot_index]

        determinant = determinant * ((-1) ** (eliminated_matrix.row_swaps % 2))

        return determinant
    
    def rank(self) -> int:
        eliminated_matrix = self.elimination()
        eliminated_matrix_list = [row[:] for row in eliminated_matrix.values]

        non_zero = 0

        for row in eliminated_matrix_list:
            row_is_non_zero = False
            for element in row:
                if element != 0:
                    row_is_non_zero = True
                    break
            if row_is_non_zero:
                non_zero += 1
        
        return non_zero
    
    def solve(self, b: Self|list) -> VectorSpan|None:
        if not isinstance(b, Matrix): # Ensure b is in matrix form
            b = Matrix([[val] for val in b])

        if len(b) != self.matrix_type()[0]: #we need to make sure the vector and matrix are even compatible
            raise ValueError("Right-hand side vector length must match matrix row count.")
        
        #in the next step we will create a augmented matrix for our elimination. (A|b)
        augmented = Matrix([row + b_row for row, b_row in zip(self.values, b.values)])

        # Perform Gaussian elimination on the augmented matrix
        eliminated_matrix = augmented.elimination()
        m, n = eliminated_matrix.matrix_type()
        augmented_list = [row[:] for row in eliminated_matrix.values]

        # Back-substitution
        x = [0] * (n - 1)  # the solution vector's lenght is one less than the number of columns, as the last column of a augmented matrix is b.

        if self.rank() < augmented.rank(): #based on the Frobenius theorem
            return None 
        
        if self.rank() == augmented.rank() and self.rank() < n:
            #there are infinate solutions in this case. Firstly, we find a particular solution by back-substitution with free variables equal to 0
            particular_solution = [0] * (n - 1)
            free_variables = []
            pivot_columns = []

            for i in range(len(augmented_list)):
                row = augmented_list[i]
                for j in range(n - 1):
                    if row[j] != float(0):
                        pivot_columns.append(j)
                        break
            free_indices = [j for j in range(n - 1) if j not in pivot_columns]

            for i in range(len(augmented_list) - 1, -1, -1):
                pivot = None
                for j in range(n - 1):
                    if augmented_list[i][j] != float(0):
                        pivot = j
                        break
                
                if pivot != None:
                    right = augmented_list[i][-1]

                    for k in range(pivot + 1, n - 1):
                        right -= augmented_list[i][k] * particular_solution[k]
                    
                    particular_solution[pivot] = right / augmented_list[i][pivot]
            
            for free in free_indices:
                vector = [0] * (n - 1)
                vector[free] = 1

                for i in range(len(augmented_list) -1, -1, -1):
                    pivot = None

                    for j in range(n - 1):
                        if augmented_list[i][j] != float(0):
                            pivot = j
                            break
                    if pivot != None:
                        right = -augmented_list[i][free]
                        for k in range(pivot + 1, n - 1):
                            right -= augmented_list[i][k] * vector[k]
                        
                        vector[pivot] = right / augmented_list[i][pivot]
                free_variables.append(vector)
            
            return VectorSpan(particular_solution, free_variables)

        for i in range(min(m, n - 1) - 1, -1, -1):
            # Find pivot position
            pivot = augmented_list[i][i]
            if pivot == 0:
                # Could be underdetermined
                continue
            right = augmented_list[i][-1]
            for j in range(i + 1, n - 1):
                right -= augmented_list[i][j] * x[j]
            x[i] = right / pivot

        return VectorSpan(x, [0 for _ in len(x)])
    
    def inverse(self) -> Self:
        n, m = self.matrix_type()
        if n != m:
            raise ValueError("Inverse is defined for square matrices only")
        
        # now we creat a matrix augmented with an identity matrix on the right
        identity_matrix = Matrix.identity(n)
        augmented_matrix = Matrix([row + id_row for row, id_row in zip(self.values, identity_matrix.values)])

        # there is no need to chech if the matrix is regulat, as there is a ValueError for singulat matrices in the elimination_J()-method
        eliminated = augmented_matrix.elimination_J() 
        eliminated_list = [row[:] for row in eliminated.values]

        inverse_values = [row[n:] for row in eliminated_list]

        return Matrix(inverse_values)
    
    def image(self) -> VectorSpan:
        eliminated = self.elimination()
        m, n = eliminated.matrix_type()
        eliminated_list = [row[:] for row in eliminated.values]

        pivot_columns = []
        for i in range(m):
            for j in range(n):
                if eliminated_list[i][j] != float(0):
                    pivot_columns.append(j)
                    break
        
        generators = [[self.values[i][j] for i in range(m)] for j in pivot_columns]

        particular = [float(0)] * m
        return VectorSpan(particular, generators)


    def kernel(self) -> VectorSpan:
        zero_vector = [float(0)] * self.matrix_type()[0] #trivial kernel for homogenous equation systems
        #kernel is defined as the set of all vectors for which it holds that they will be projected onto zero. That is equvalent to the solution of a homogenous equation system
        result = self.solve([zero_vector]) 

        # there is no need for a case of an empty solution set, as homogenous systems always have at least the trivial solution
        if isinstance(result, list):
            return VectorSpan(result, [])
        
        else:
            return result
    
    def power(self, k: int) -> Self:
        if k < 0:
            raise ValueError("Negative powers not supported (use inverse)")
        
        if self.matrix_type()[0] != self.matrix_type()[1]:
            raise ValueError("Power is defined for square matrices only")
        
        n = self.matrix_type()[0]
        
        result = Matrix.identity(n)
        for _ in range(k):
            result = result * self
        return result
        
    def sin(self, decimal: int) -> Self:
        if self.matrix_type()[0] != self.matrix_type()[1]:
            raise ValueError("Sine is defined for square matrices only.")
        
        n = self.matrix_type()[0]
        
        #we will start with a zero-matrix
        result = Matrix([[0.0 for _ in range(n)] for _ in range(n)])
        k = 0
        max_iter = 50

        while k < max_iter:
            coeff = ((-1) ** k) / factorial(2 * k + 1)
            term = self.power(2 * k + 1).scalar_multiplication(coeff)

            # addition of matrices as defined by a magical method previously
            new_result = result + term

            # we break the cycle whenever the result "seems" stable on given decimal places.
            max_diff = max(abs(new_result.values[i][j] - result.values[i][j]) 
                       for i in range(n) for j in range(n))
            if max_diff < 10 ** (-decimal):
                break

            result = new_result
            k += 1

        return result

    def cos(self, decimal: int) -> Self:
        if self.matrix_type()[0] != self.matrix_type()[1]:
            raise ValueError("Cosine is defined for square matrices only.")
        
        n = self.matrix_type()[0]

        #we will start with an identity matrix
        result = Matrix.identity(n)
        self_squared = self * self

        #the first power
        current_power = self_squared
        k = 1
        max_iter = 50

        while k < max_iter:
            coeff = ((-1) ** k) / factorial(2 * k)
            term = current_power.scalar_multiplication(coeff)
            new_result = result + term

            # we break the cycle whenever the result "seems" stable on given decimal places.
            max_diff = max(abs(new_result.values[i][j] - result.values[i][j]) 
                       for i in range(n) for j in range(n))
            if max_diff < 10 ** (-decimal):
                break
            
            result = new_result
            current_power = current_power * (self_squared)
            k += 1

        return result

    def exp(self, decimal: int) -> Self:
        if self.matrix_type()[0] != self.matrix_type()[1]:
            raise ValueError("Exponential is defined for square matrices only.")

        n = self.matrix_type()[0]

        #we will start with an identity matrix
        result = Matrix.identity(n)

        current_power = self
        k = 1
        max_iter = 50

        while k < max_iter:
            coeff = 1 / factorial(k)
            term = current_power.scalar_multiplication(coeff)
            new_result = result + term

            # we break the cycle whenever the result "seems" stable on given decimal places.
            max_diff = max(abs(new_result.values[i][j] - result.values[i][j]) 
                       for i in range(n) for j in range(n))
            if max_diff < 10 ** (-decimal):
                break
            
            result = new_result
            current_power = current_power * self
            k += 1

        return result