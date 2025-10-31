#include <iostream>
#include <iomanip>
#include <stdexcept>
#include <cmath>
#include <fstream>
#include <random>
#include <string>
#include <algorithm>

class Matrix {
private:
    double** data;
    int rows, cols;

public:
    Matrix(int n, int m) : rows(n), cols(m) {
        data = new double*[rows];
        for (int i = 0; i < rows; i++) {
            data[i] = new double[cols];
            for (int j = 0; j < cols; j++) {
                data[i][j] = 0.0;
            }
        }
    }
    
    Matrix(int n) : rows(n), cols(n) {
        data = new double*[rows];
        for (int i = 0; i < rows; i++) {
            data[i] = new double[cols];
            for (int j = 0; j < cols; j++) {
                data[i][j] = 0.0;
            }
        }
    }
    
    // Конструктор копирования
    Matrix(const Matrix& other) : rows(other.rows), cols(other.cols) {
        data = new double*[rows];
        for (int i = 0; i < rows; i++) {
            data[i] = new double[cols];
            for (int j = 0; j < cols; j++) {
                data[i][j] = other.data[i][j];
            }
        }
    }
    
    // Оператор присваивания
    Matrix& operator=(const Matrix& other) {
        if (this != &other) {
            // Освобождаем старую память
            for (int i = 0; i < rows; i++) {
                delete[] data[i];
            }
            delete[] data;
            
            // Выделяем новую память
            rows = other.rows;
            cols = other.cols;
            data = new double*[rows];
            for (int i = 0; i < rows; i++) {
                data[i] = new double[cols];
                for (int j = 0; j < cols; j++) {
                    data[i][j] = other.data[i][j];
                }
            }
        }
        return *this;
    }
    
    // Деструктор
    ~Matrix() {
        for (int i = 0; i < rows; i++) {
            delete[] data[i];
        }
        delete[] data;
    }
    
    double& operator()(int i, int j) {
        if (i < 0 || i >= rows || j < 0 || j >= cols) {
            throw std::out_of_range("Matrix index out of bounds");
        }
        return data[i][j];
    }
    
    double operator()(int i, int j) const {
        if (i < 0 || i >= rows || j < 0 || j >= cols) {
            throw std::out_of_range("Matrix index out of bounds");
        }
        return data[i][j];
    }
    
    int getRows() const { return rows; }
    int getCols() const { return cols; }
    
    void print() const {
        for (int i = 0; i < rows; i++) {
            for (int j = 0; j < cols; j++) {
                std::cout << std::setw(12) << std::setprecision(6) << data[i][j] << " ";
            }
            std::cout << std::endl;
        }
    }
    
    // Вывод только первых 5x5 элементов для больших матриц
    void printHead(int max_rows = 5, int max_cols = 5) const {
        int show_rows = std::min(rows, max_rows);
        int show_cols = std::min(cols, max_cols);
        
        std::cout << "Matrix " << rows << "x" << cols << " (showing first " 
                  << show_rows << "x" << show_cols << "):" << std::endl;
        
        for (int i = 0; i < show_rows; i++) {
            for (int j = 0; j < show_cols; j++) {
                std::cout << std::setw(12) << std::setprecision(6) << data[i][j] << " ";
            }
            if (show_cols < cols) {
                std::cout << "...";
            }
            std::cout << std::endl;
        }
        if (show_rows < rows) {
            std::cout << "..." << std::endl;
        }
    }
    
    static Matrix identity(int n) {
        Matrix I(n);
        for (int i = 0; i < n; i++) {
            I(i, i) = 1.0;
        }
        return I;
    }
};

// Функция для чтения матрицы из файла
Matrix readMatrixFromFile(const char* filename) {
    std::ifstream file(filename);
    if (!file.is_open()) {
        throw std::runtime_error("Cannot open file: " + std::string(filename));
    }
    
    int n;
    file >> n;
    
    Matrix A(n);
    for (int i = 0; i < n; i++) {
        for (int j = 0; j < n; j++) {
            if (!(file >> A(i, j))) {
                throw std::runtime_error("Error reading matrix data");
            }
        }
    }
    
    file.close();
    return A;
}

// Функция для генерации случайной матрицы
Matrix generateRandomMatrix(int n, double min_val = 1.0, double max_val = 10.0) {
    Matrix A(n);
    
    std::random_device rd;
    std::mt19937 gen(rd());
    std::uniform_real_distribution<double> dist(min_val, max_val);
    
    for (int i = 0; i < n; i++) {
        for (int j = 0; j < n; j++) {
            A(i, j) = dist(gen);
        }
    }
    
    return A;
}

// Функция для сохранения матрицы в файл
void saveMatrixToFile(const Matrix& A, const char* filename) {
    std::ofstream file(filename);
    if (!file.is_open()) {
        throw std::runtime_error("Cannot create file: " + std::string(filename));
    }
    
    int n = A.getRows();
    file << n << std::endl;
    
    for (int i = 0; i < n; i++) {
        for (int j = 0; j < n; j++) {
            file << std::setprecision(15) << A(i, j) << " ";
        }
        file << std::endl;
    }
    
    file.close();
    std::cout << "Matrix saved to: " << filename << std::endl;
}

// LU-разложение
bool luDecomposition(const Matrix& A, Matrix& L, Matrix& U) {
    int n = A.getRows();
    
    for (int i = 0; i < n; i++) {
        // Верхняя треугольная матрица U
        for (int j = i; j < n; j++) {
            double sum = 0.0;
            for (int k = 0; k < i; k++) {
                sum += L(i, k) * U(k, j);
            }
            U(i, j) = A(i, j) - sum;
        }
        
        // Проверка на вырожденность
        if (std::abs(U(i, i)) < 1e-12) {
            return false;
        }
        
        // Нижняя треугольная матрица L
        for (int j = i; j < n; j++) {
            if (i == j) {
                L(i, i) = 1.0;
            } else {
                double sum = 0.0;
                for (int k = 0; k < i; k++) {
                    sum += L(j, k) * U(k, i);
                }
                L(j, i) = (A(j, i) - sum) / U(i, i);
            }
        }
    }
    
    return true;
}

// Решение системы L*y = b (прямая подстановка)
void forwardSubstitution(const Matrix& L, const double* b, double* y) {
    int n = L.getRows();
    
    for (int i = 0; i < n; i++) {
        double sum = 0.0;
        for (int j = 0; j < i; j++) {
            sum += L(i, j) * y[j];
        }
        y[i] = (b[i] - sum) / L(i, i);
    }
}

// Решение системы U*x = y (обратная подстановка)
void backwardSubstitution(const Matrix& U, const double* y, double* x) {
    int n = U.getRows();
    
    for (int i = n - 1; i >= 0; i--) {
        double sum = 0.0;
        for (int j = i + 1; j < n; j++) {
            sum += U(i, j) * x[j];
        }
        
        if (std::abs(U(i, i)) < 1e-12) {
            throw std::runtime_error("Matrix is singular");
        }
        
        x[i] = (y[i] - sum) / U(i, i);
    }
}

// Нахождение обратной матрицы с помощью LU-разложения
Matrix inverseMatrix(const Matrix& A) {
    int n = A.getRows();
    
    Matrix L(n), U(n);
    
    // Выполняем LU-разложение
    if (!luDecomposition(A, L, U)) {
        throw std::runtime_error("Matrix is singular, inverse does not exist");
    }
    
    // Создаем единичную матрицу
    Matrix I = Matrix::identity(n);
    Matrix invA(n);
    
    double* b = new double[n];
    double* y = new double[n];
    double* x = new double[n];
    
    // Для каждого столбца единичной матрицы решаем систему A*x = e_i
    for (int col = 0; col < n; col++) {
        // Формируем правую часть (столбец единичной матрицы)
        for (int i = 0; i < n; i++) {
            b[i] = I(i, col);
        }
        
        // Решаем L*y = b
        forwardSubstitution(L, b, y);
        
        // Решаем U*x = y
        backwardSubstitution(U, y, x);
        
        for (int i = 0; i < n; i++) {
            invA(i, col) = x[i];
        }
    }
    
    delete[] b;
    delete[] y;
    delete[] x;
    
    return invA;
}

void printHelp() {
    std::cout << "Usage:" << std::endl;
    std::cout << "  program                     - interactive input" << std::endl;
    std::cout << "  program <filename>          - read matrix from file" << std::endl;
    std::cout << "  program generate <size>     - generate random matrix" << std::endl;
    std::cout << "  program --help              - show this help" << std::endl;
    std::cout << std::endl;
    std::cout << "Examples:" << std::endl;
    std::cout << "  program                     # Interactive mode" << std::endl;
    std::cout << "  program matrix.txt          # Read from file" << std::endl;
    std::cout << "  program generate 10         # Generate 10x10 matrix" << std::endl;
    std::cout << std::endl;
    std::cout << "Output files:" << std::endl;
    std::cout << "  matrix.txt        - original matrix" << std::endl;
    std::cout << "  inverse_matrix.txt - inverse matrix" << std::endl;
}

int main(int argc, char* argv[]) {
    try {
        Matrix A(1);
        bool should_save_inverse = false;
        bool is_large_matrix = false;
        
        // Обработка аргументов командной строки
        if (argc == 1) {
            // Ввод с клавиатуры
            std::cout << "Interactive mode" << std::endl;
            int n;
            std::cout << "Enter matrix size (n): ";
            std::cin >> n;
            
            if (n <= 0) {
                throw std::invalid_argument("Matrix size must be positive");
            }
            
            A = Matrix(n);
            
            std::cout << "Enter matrix elements " << n << "x" << n << ":" << std::endl;
            for (int i = 0; i < n; i++) {
                std::cout << "Row " << (i + 1) << ": ";
                for (int j = 0; j < n; j++) {
                    if (!(std::cin >> A(i, j))) {
                        throw std::runtime_error("Error reading input");
                    }
                }
            }
            
            // Сохраняем введенную матрицу
            saveMatrixToFile(A, "matrix.txt");
            should_save_inverse = true;
            
            if (n > 50) {
                is_large_matrix = true;
            }
        } 
        else if (argc == 2) {
            std::string arg = argv[1];
            if (arg == "--help" || arg == "-h") {
                printHelp();
                return 0;
            } else {
                // Чтение из файла
                std::cout << "Reading from file: " << arg << std::endl;
                A = readMatrixFromFile(argv[1]);
                should_save_inverse = true;
                
                if (A.getRows() > 50) {
                    is_large_matrix = true;
                }
            }
        }
        else if (argc == 3) {
            std::string command = argv[1];
            
            if (command == "generate") {
                int n = std::stoi(argv[2]);
                if (n <= 0) {
                    throw std::invalid_argument("Matrix size must be positive");
                }
                
                // Для больших матриц убираем вывод
                if (n > 50) {
                    is_large_matrix = true;
                    std::cout << "Generating large matrix " << n << "x" << n << "..." << std::endl;
                } else {
                    std::cout << "Generating random matrix " << n << "x" << n << "..." << std::endl;
                }
                
                A = generateRandomMatrix(n);
                
                saveMatrixToFile(A, "matrix.txt");
                should_save_inverse = true;
            }
            else {
                std::cerr << "Unknown command: " << command << std::endl;
                printHelp();
                return 1;
            }
        }
        else {
            std::cerr << "Invalid arguments!" << std::endl;
            printHelp();
            return 1;
        }
        
        // Для больших матриц - минимальный вывод
        if (!is_large_matrix) {
            std::cout << "\nOriginal matrix:" << std::endl;
            if (A.getRows() > 5) {
                A.printHead();
            } else {
                A.print();
            }
        }
        
        // LU-разложение
        if (is_large_matrix) {
            std::cout << "Computing LU decomposition..." << std::endl;
        }
        
        Matrix L(A.getRows()), U(A.getRows());
        if (!luDecomposition(A, L, U)) {
            std::cout << "LU decomposition failed (matrix is singular)" << std::endl;
            return 1;
        }
        
        // Нахождение обратной матрицы
        if (is_large_matrix) {
            std::cout << "Computing inverse matrix..." << std::endl;
        } else {
            std::cout << "\nCalculating inverse matrix..." << std::endl;
        }
        
        Matrix invA = inverseMatrix(A);
        
        // Сохранение обратной матрицы в файл
        if (should_save_inverse) {
            saveMatrixToFile(invA, "inverse_matrix.txt");
        }
        
        std::cout << "\nCalculation completed successfully!" << std::endl;
        std::cout << "Files created: matrix.txt, inverse_matrix.txt" << std::endl;
        
    } catch (const std::exception& e) {
        std::cerr << "Error: " << e.what() << std::endl;
        return 1;
    }
    
    return 0;
}