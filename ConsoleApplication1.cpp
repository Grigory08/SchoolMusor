#pragma once

#include <algorithm>
#include <cmath>
#include <deque>
#include <iomanip>
#include <iostream>
#include <map>
#include <random>
#include <set>
#include <stack>
#include <string>
#include <unordered_map>
#include <vector>
#include <climits>

class ConstMatrixView {
public:
    ConstMatrixView(const double* data, size_t i, size_t j, size_t row, size_t col, size_t size_row, size_t size_col) {
        rows_ = row;
        cols_ = col;

        if (i + rows_ > size_row || j + cols_ > size_col || rows_ <= 0 || cols_ <= 0) {
            throw std::invalid_argument("");
        }

        stride_ = i * size_col + j;
        size_col_ = size_col;
        data_ = data;
    }
    ~ConstMatrixView() {
        rows_ = 0;
        cols_ = 0;
        stride_ = 0;
        data_ = nullptr;
    }

    const double& operator()(size_t i, size_t j) {
        i += stride_ / size_col_;
        j += stride_ % size_col_;
        if (i >= rows_ || j >= cols_) {
            throw std::out_of_range("Matrix index out of range");
        }
        return data_[index(i, j)];
    }
    const double& at(size_t i, size_t j) {
        return operator()(i, j);
    }

    size_t rows()const { return rows_; }
    size_t cols()const { return cols_; }
private:
    const double* data_;
    size_t rows_;
    size_t cols_;
    size_t stride_;
    size_t size_col_;

    size_t index(size_t i, size_t j) const {
        return i * cols_ + j;
    }
};

class MatrixView {
public:
    MatrixView(double* data, size_t i, size_t j, size_t row, size_t col, size_t size_row, size_t size_col) {
        rows_ = row;
        cols_ = col;

        if (i + rows_ > size_row || j + cols_ > size_col || rows_ <= 0 || cols_ <= 0) {
            throw std::invalid_argument("");
        }

        stride_ = i * size_col + j;
        size_col_ = size_col;
        data_ = data;
    }
    ~MatrixView() {
        rows_ = 0;
        cols_ = 0;
        stride_ = 0;
        data_ = nullptr;
    }

    double& operator()(size_t i, size_t j) {
        i += stride_ / size_col_;
        j += stride_ % size_col_;
        if (i >= rows_ || j >= cols_) {
            throw std::out_of_range("Matrix index out of range");
        }
        return data_[index(i, j)];
    }
    double& at(size_t i, size_t j) {
        return operator()(i, j);
    }

    size_t rows()const { return rows_; }
    size_t cols()const { return cols_; }
private:
    double* data_;
    size_t rows_;
    size_t cols_;
    size_t stride_;
    size_t size_col_;

    size_t index(size_t i, size_t j) const {
        return i * cols_ + j;
    }
};

class DenseMatrix {
public:
    DenseMatrix() {
        rows_ = 0;
        cols_ = 0;
        data_ = nullptr;
    }
    DenseMatrix(size_t rows = 0, size_t cols = 0) : rows_(rows), cols_(cols), data_(nullptr) {
        if (rows_ > 0 && cols_ > 0) {
            data_ = new double[rows_ * cols_]();
        }
    }
    DenseMatrix(const DenseMatrix& other) {
        rows_ = other.rows_;
        cols_ = other.cols_;
        data_ = new double[rows_ * cols_];
        for (int i = 0; i < (int)(rows_ * cols_); i++) {
            data_[i] = other.data_[i];
        }
    }
    DenseMatrix(DenseMatrix&& other) {
        rows_ = other.rows_;
        cols_ = other.cols_;
        data_ = other.data_;

        other.rows_ = 0;
        other.cols_ = 0;
        other.data_ = nullptr;
    }
    DenseMatrix(std::initializer_list<std::initializer_list<double>> matrix) {
        rows_ = matrix.size();
        cols_ = 0;
        for (auto row : matrix) {
            cols_ = std::max(cols_, row.size());
        }
        data_ = new double[rows_ * cols_];
        for (int i = 0; i < (int)(rows_ * cols_); i++)data_[i] = 0;
        int index = 0;
        int cnt = 0;
        data_[0] = (double)0;
        for (auto row : matrix) {
            index = cnt * (int)cols_;
            for (auto i:row) {
                data_[index++] = i;
            }
            cnt++;
        }
    }

    ~DenseMatrix() {
        rows_ = 0;
        cols_ = 0;
        delete[] data_;
    }

    friend void swap(DenseMatrix& first, DenseMatrix& second);

    DenseMatrix& operator=(DenseMatrix second) {
        swap(*this, second);
        return *this;
    }

    DenseMatrix operator+(DenseMatrix other) {
        if (rows_ != other.rows_ || cols_ != other.cols_) {
            throw std::invalid_argument("Bad matrix sizes");
        }

        DenseMatrix result(rows_, cols_);
        for (size_t i = 0; i < rows_ * cols_; i++) {
            result.data_[i] = data_[i] + other.data_[i];
        }
        return result;
    }
    DenseMatrix operator-(DenseMatrix other) {
        if (rows_ != other.rows_ || cols_ != other.cols_) {
            throw std::invalid_argument("Bad matrix sizes");
        }

        DenseMatrix result(rows_, cols_);
        for (size_t i = 0; i < rows_ * cols_; i++) {
            result.data_[i] = data_[i] - other.data_[i];
        }
        return result;
    }
    DenseMatrix operator*(DenseMatrix other) {
        if (cols_ != other.rows_) {
            throw std::invalid_argument("Bad matrix sizes");
        }

        DenseMatrix result(rows_, other.cols_);
        for (size_t i = 0; i < rows_; i++) {
            for (size_t j = 0; j < other.cols_; j++) {
                double sum = 0.0;
                for (size_t k = 0; k < cols_; k++) {
                    sum += data_[index(i, k)] * other.data_[other.index(k, j)];
                }
                result.data_[result.index(i, j)] = sum;
            }
        }
        return result;
    }

    DenseMatrix operator*(double other) {
        DenseMatrix result(rows_, cols_);
        for (size_t i = 0; i < rows_ * cols_; i++) {
            result.data_[i] = data_[i] * other;
        }
        return result;
    }

    DenseMatrix& operator+=(DenseMatrix other) {
        *this = *this + other;
        return *this;
    }
    DenseMatrix& operator-=(DenseMatrix other) {
        *this = *this - other;
        return *this;
    }
    DenseMatrix& operator*=(DenseMatrix other) {
        *this = *this * other;
        return *this;
    }

    DenseMatrix& operator*=(double other) {
        *this = *this * other;
        return *this;
    }

    friend std::ostream& operator<<(std::ostream& out, DenseMatrix& matrix);
    friend std::istream& operator>>(std::istream& in, DenseMatrix& matrix);

    double& operator()(size_t i, size_t j) {
        if (i >= rows_ || j >= cols_) {
            throw std::out_of_range("Matrix index out of range");
        }
        return data_[index(i, j)];
    }
    double& at(size_t i, size_t j) {
        return operator()(i, j);
    }

    MatrixView SubView(size_t r0, size_t c0, size_t r1, size_t c1) {
        return MatrixView(data_, r0, c0, (r1 - r0 + 1), (c1 - r0 + 1), rows_, cols_);
    }
    MatrixView row(size_t i) {
        return MatrixView(data_, i, 0, 1, cols_, rows_, cols_);
    }
    MatrixView col(size_t j) {
        return MatrixView(data_, 0, j, rows_, 1, rows_, cols_);
    }

    ConstMatrixView SubView(size_t r0, size_t c0, size_t r1, size_t c1)const {
        return ConstMatrixView(data_, r0, r0, (r1 - r0 + 1), (c1 - c0 + 1), rows_, cols_);
    }
    ConstMatrixView row(size_t i)const {
        return ConstMatrixView(data_, i, 0, 1, cols_, rows_, cols_);
    }
    ConstMatrixView col(size_t j)const {
        return ConstMatrixView(data_, 0, j, rows_, 1, rows_, cols_);
    }

    size_t rows() const { return rows_; }
    size_t cols() const { return cols_; }

    double* data() { return data_; }

private:
    size_t rows_;
    size_t cols_;
    double* data_;

    size_t index(size_t i, size_t j) const {
        return i * cols_ + j;
    }
};

void swap(DenseMatrix& first, DenseMatrix& second) {
    std::swap(first.rows_, second.rows_);
    std::swap(first.cols_, second.cols_);
    std::swap(first.data_, second.data_);
}

std::ostream& operator<<(std::ostream& out, DenseMatrix& matrix) {
    out << matrix.rows_ << ' ' << matrix.cols_ << std::endl;
    for (int i = 0; i < (int)matrix.rows_; i++) {
        for (int j = 0; j < (int)matrix.cols_; j++) {
            out << matrix.data_[(int)matrix.index(i, j)] << ' ';
        }
        out << std::endl;
    }
    return out;
}
std::istream& operator>>(std::istream& in, DenseMatrix& matrix) {
    for (int i = 0; i < (int)matrix.rows_; i++) {
        for (int j = 0; j < (int)matrix.cols_; j++) {
            in >> matrix.data_[matrix.index(i, j)];
        }
    }
    return in;
}

signed main() {
    DenseMatrix matrix1({ {1, 2},{1, 4},{3, 5},{1, 7} });
    //std::cout << matrix1 << '\n';

    DenseMatrix matrix2(4, 2);
    //std::cout << matrix2 << '\n';

    DenseMatrix matrix3(matrix1);
    //std::cout << matrix3 << '\n';

    DenseMatrix sum_12 = matrix1 + matrix2;
    //std::cout << sum_12 << '\n';

    DenseMatrix mult_31 = matrix3 * (double)2;
    //std::cout << mult_31 << '\n';

    matrix2 -= matrix1;
    //std::cout << matrix2 << '\n';

    //std::cout << matrix1(0, 0) << '\n';

    MatrixView view1 = matrix1.SubView(0, 0, 1, 1);

    std::cout << matrix1 << '\n';

    std::cout << view1.rows() << ' ' << view1.cols() << '\n';

    std::cout << view1(0, 0) << '\n';
}
