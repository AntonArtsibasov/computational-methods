
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%                        Лабораторная работа №1
%    "Прямые методы решения систем линейных алгебраических уравнений"
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%




classdef Lib1
    methods (Static = true)


        % +++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
        % Функция для реализации обратного хода метода Гаусса
        function X = Back_substitution(R, B)

            % Находим число n - размер матрицы R
            n = length(B);

            % X - решение системы (пока что нулевой вектор)
            X = zeros(n,1);

            % Находим X(n)
            X(n) = B(n)/R(n,n);

            % Находим остальные элементы вектора X
            for i = (n-1):-1:1
                M = 0;
                for j = i+1:n
                    M = M + R(i,j)*X(j);
                end
                X(i) = (B(i) - M)/R(i,i);
            end
        end







        % +++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
        % Функция для оценки числа обусловленности матрицы A
        function [matrix_is_singular, min_inf_M, min_1_M, dB_inf, dB_1] = Condition_number_estimation(A, B, Eps)

            % Находим решение исходной СЛАУ, заодно получаем информацию о
            % вырожденности матрицы А
            [X, Q, R, matrix_is_singular] = Lib1.QR_factorization_method_for_solving_linear_systems(A,B,Eps);

            % Переменные оценок чисел обусловленности
            min_inf_M = 0;
            min_1_M = 0;

            % Находим длину вектора правой части B
            n = length(B);

            % Задаем в-ры, при которых возникает максимальная оценка card A
            % (по нормам inf и 1 соответственно)
            dB_inf = zeros(n,1);
            dB_1 = zeros(n,1);

            % Производим оценку числа обусловленности, если матрица не
            % вырождена
            if ~matrix_is_singular
                for k=1:(2*n)
                    % Создаем в-р смещения
                    dB = zeros(n,1);
                    dB(floor((k+1)/2)) = (-1)^(mod(k,2) + 1) * 0.01;

                    % Создаем в-р правой части для верхнетреугольной матрицы R
                    b_new = Q'*(B + dB);

                    % Находим решение СЛАУ с возмущенной правой частью
                    X2 = Lib1.Back_substitution(R, b_new);
                    dX = X2 - X;

                    % Число, оценивающее снизу cond A (для нормы inf)
                    min_inf = Lib1.norm_v_inf(dX) * Lib1.norm_v_inf(B) / Lib1.norm_v_inf(X) / Lib1.norm_v_inf(dB);

                    % Число, оценивающее снизу cond A (для нормы 1)
                    min_1 = Lib1.norm_v_1(dX) * Lib1.norm_v_1(B) / Lib1.norm_v_1(X) / Lib1.norm_v_1(dB);

                    % Сравниваем с уже найденными ранее оценками (по норме inf)
                    if min_inf > min_inf_M
                        min_inf_M = min_inf;
                        % Запоминаем конкретный номер
                        j_inf = k;
                    end

                    % Сравниваем с уже найденными ранее оценками (по норме 1)
                    if min_1 > min_1_M
                        min_1_M = min_1;
                        % Запоминаем конкретный номер
                        j_1 = k;
                    end
                end

                % Находим в-р, при которых возникла максимальная оценка card A (inf)
                dB_inf(floor((j_inf + 1)/2)) = (-1)^(mod(j_inf,2) + 1) * 0.01;

                % Находим в-р, при которых возникла максимальная оценка card A (1)
                dB_1(floor((j_1 + 1)/2)) = (-1)^(mod(j_1,2) + 1) * 0.01;
            end
        end







        % +++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
        % Функция для нахождения решения СЛАУ методом Жордана - Гаусса
        % (зануляются элементы и ниже, и выше главной диагонали, т.е.
        % матрица приводится к диагональному виду)
        function [X, A_res, B_res, matrix_is_singular] = Gauss_Jordan_elimination_method_with_partial_pivoting(A,B,Eps)

            % Находим длину вектора B
            n = length(B);

            % Логическая переменная, отвечающая за вырожденность матрицы
            boolean matrix_is_singular;
            matrix_is_singular = false;


            % Начало метода Гаусса
            for i = 1:n

                % Реализуем метод Гаусса с частичным выбором главного
                % элемента (в начале ищем ту строку, в которой достигается
                % максимальное по модулю значение элемента, а затем меняем
                % исходную строку с уже найденной)
                i_max = 0;
                max = 0;
                for i_ = i:n
                    if abs(A(i_,i))>max
                        max = abs(A(i_,i));
                        i_max = i_;
                    end
                end

                % Проводим проверку матрицы А на невырожденность.
                % Если все числа не выше главной диагонали оказались по
                % модулю < Eps, то считаем, что detA = 0
                if (abs(A(i_max,i))<Eps)
                    matrix_is_singular = true;
                    continue
                end

                % Если оказалось, что в данном столбце не выше главной
                % диагонали существует элемент по модулю > 0, то меняем
                % местами строки
                if (i_max~=i)
                    for j = i:n
                        buf = A(i,j);
                        A(i,j) = A(i_max,j);
                        A(i_max,j) = buf;
                    end
                    buf = B(i);
                    B(i) = B(i_max);
                    B(i_max) = buf;
                end

                % Делим элементы i-ой строки на A(i,i)
                for j = (i+1):n
                    A(i,j) = A(i,j)/A(i,i);
                end

                B(i) = B(i)/(A(i,i));
                A(i,i)=1;

                % Вычитаем из всех нижних строк i-ую строку, умноженную на A(i_,i)
                for i_ = (i+1):n
                    B(i_) = B(i_) - A(i_,i)*B(i);
                    for j_ = (i+1):n
                        A(i_,j_) = A(i_,j_) - A(i_,i)*A(i,j_);
                    end
                    A(i_,i) = 0;
                end

                % Вычитаем из всех верхних строк i-ую строку, умноженную на A(i_,i)
                for i_ = (i-1):-1:1
                    B(i_) = B(i_) - A(i_,i)*B(i);
                    for j_ = (i+1):n
                        A(i_,j_) = A(i_,j_) - A(i_,i)*A(i,j_);
                    end
                    A(i_,i) = 0;
                end
            end

            % Задаем вектор решения СЛАУ
            X = zeros(n,1);

            % Узнаем, вырождена ли матрица
            if abs(A(n,n)) < Eps
                matrix_is_singular = true;
            else
                % Если матрица невырождена, то находим решение
                for i = 1:n
                    X(i) = B(i);
                end
            end


            % Помимо самого решения, возвращаем конечный вид матрицы A и
            % вектора правой части B
            A_res = A;
            B_res = B;
        end








        % +++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
        % Функция для нахождения решения СЛАУ методом Гаусса (с частичным
        % выбором главного элемента)
        function [X, A_res, B_res, matrix_is_singular] = Gaussian_elimination_method_with_partial_pivoting(A, B, Eps)

            % Находим длину вектора B
            n = length(B);

            % Логическая переменная, отвечающая за вырожденность матрицы
            boolean matrix_is_singular;
            matrix_is_singular = false;


            % Начало метода Гаусса
            for i = 1:(n-1)

                % Реализуем метод Гаусса с частичным выбором главного
                % элемента (в начале ищем ту строку, в которой достигается
                % максимальное по модулю значение элемента, а затем меняем
                % исходную строку с уже найденной)
                i_max = 0;
                max = 0;
                for i_ = i:n
                    if abs(A(i_,i))>max
                        max = abs(A(i_,i));
                        i_max = i_;
                    end
                end

                % Проводим проверку матрицы А на вырожденность.
                % Если все числа не выше главной диагонали оказались по
                % модулю < Eps, то считаем, что матрица вырождена
                if (abs(A(i_max,i))<Eps)
                    matrix_is_singular = true;
                    continue
                end

                % Если оказалось, что в данном столбце не выше главной
                % диагонали существуем элемент по модулю > 0, то меняем
                % местами строки
                if (i_max~=i)
                    for j = i:n
                        buf = A(i,j);
                        A(i,j) = A(i_max,j);
                        A(i_max,j) = buf;
                    end
                    buf = B(i);
                    B(i) = B(i_max);
                    B(i_max) = buf;
                end

                % Делим элементы i-ой строки на A(i,i)
                for j = (i+1):n
                    A(i,j) = A(i,j)/A(i,i);
                end

                B(i) = B(i)/(A(i,i));
                A(i,i)=1;

                % Вычетаем из всех нижних строк i-ую строку, умноженную на A(i_,i)
                for i_ = (i+1):n
                    B(i_) = B(i_) - A(i_,i)*B(i);
                    for j_ = (i+1):n
                        A(i_,j_) = A(i_,j_) - A(i_,i)*A(i,j_);
                    end
                    A(i_,i) = 0;
                end
            end


            % Проверяем, вырождена ли матрица
            if abs(A(n,n)) < Eps
                matrix_is_singular = true;

                % Если вырождена, то решение формально принимаем нулевым
                X = zeros(n, 1);
            else
                % Если матрица не вырождена, то применяем обратный ход метода Гаусса
                X = Lib1.Back_substitution(A, B);
            end


            % Помимо самого решения, возвращаем конечный вид матрицы A и
            % вектора правой части B
            A_res = A;
            B_res = B;
        end






        % +++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
        % Функция для нахождения решения СЛАУ методом Гаусса (с полным
        % выбором главного элемента)
        function [X, A_res, B_res, matrix_is_singular] = Gaussian_elimination_method_with_complete_pivoting(A,B,Eps)

            % Находим длину вектора B
            n = length(B);

            % Логическая переменная, отвечающая за вырожденность матрицы
            boolean matrix_is_singular;
            matrix_is_singular = false;

            % Массивы индексов столбцов/строк соответственно
            Cols = 1:n;
            Rows = 1:n;


            % Начало метода Гаусса
            for i = 1:(n-1)

                % Реализуем метод Гаусса с полным выбором главного элемента
                % (ищем тот элемент с индексами i_max и j_max:
                % i <= i_max <= n,   i <= j_max <= n,
                % при котором достигается максимальное по модулю значение)
                i_max = i;
                j_max = i;
                max = 0;
                for i_ = i:n
                    for j_ = i:n
                        if abs(A(Rows(i_),Cols(j_)))>=max
                            max = abs(A(Rows(i_),Cols(j_)));
                            i_max = i_;
                            j_max = j_;
                        end
                    end
                end

                % Проводим проверку матрицы А на вырожденность.
                % Если все элементы A(i_,j_), i < i_ <= n,   i < j_ <= n по
                % модулю оказались меньше Eps, то считаем, что матрица
                % вырождена
                if (abs(A(Rows(i_max), Cols(j_max)))<Eps)
                    matrix_is_singular = true;
                    continue
                end

                % Если оказалось, что матрица невырождена, то меняем
                % местами строки и столбцы
                if (Rows(i_max)~=Rows(i))
                    buf = Rows(i);
                    Rows(i) = Rows(i_max);
                    Rows(i_max) = buf;
                end

                if (Cols(j_max)~=Cols(i))
                    buf = Cols(i);
                    Cols(i) = Cols(j_max);
                    Cols(j_max) = buf;
                end

                % Делим элементы i-ой строки на A(i,i)
                for j = (i+1):n
                    A(Rows(i),Cols(j)) = A(Rows(i),Cols(j))/A(Rows(i),Cols(i));
                end

                B(Rows(i)) = B(Rows(i))/(A(Rows(i),Cols(i)));
                A(Rows(i),Cols(i))=1;

                % Вычитаем из всех нижних строк i-ую строку, умноженную на A(i_,i)
                for i_ = (i+1):n
                    B(Rows(i_)) = B(Rows(i_)) - A(Rows(i_),Cols(i))*B(Rows(i));
                    for j_ = (i+1):n
                        A(Rows(i_),Cols(j_)) = A(Rows(i_),Cols(j_)) - A(Rows(i_),Cols(i))*A(Rows(i),Cols(j_));
                    end
                    A(Rows(i_),Cols(i)) = 0;
                end
            end


            % В-р решения СЛАУ (пока что нулевой вектор)
            X = zeros(n,1);


            % Узнаем, вырождена ли матрица
            if abs(A(Rows(n),Cols(n))) < Eps
                matrix_is_singular = true;
            else
                % Если матрица системы не вырождена, то находим решение
                X(Cols(n)) = B(Rows(n))/A(Rows(n),Cols(n));
                for i = (n-1):-1:1
                    M = 0;
                    for j=1+i:n
                        M = M + A(Rows(i), Cols(j)) * X(Cols(j));
                    end
                    X(Cols(i)) = B(Rows(i)) - M;
                end
            end

            

            % Помимо самого решения, возвращаем конечный вид матрицы A и
            % вектора правой части B
            A_res = zeros(n);

            for i=1:n
                for j=1:n
                    A_res(i,j) = A(Rows(i), Cols(j));
                end
            end

            B_res = zeros(n, 1);

            for i=1:n
                B_res(i) = B(Rows(i));
            end
        end







        % +++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
        % Функция для нахождения обратной матрицы к матрице A
        function [A_inv, matrix_is_singular] = Inverse_of_a_matrix(A, Eps)

            % Находим размер матрицы
            n = length(A);

            % Создаем в-р B_cur = {1, 0, 0, ... , 0}^T
            B_cur = zeros(n,1);
            B_cur(1,1) = 1;

            % Решаем 1-ую СЛАУ с в-ром B_cur в правой части (заодно 
            % получаем информацию о вырожденности матрицы А)
            [X_cur, Q, R, matrix_is_singular] = Lib1.QR_factorization_method_for_solving_linear_systems(A,B_cur,Eps);

            % Проверка матрицы А на вырожденность
            if matrix_is_singular
                A_inv = zeros(n,n);
            else
                % Если А - невыр., то продолжаем решать поочередно системы 
                % A * X_i = e_i
                % Начальное задание обратной матрицы
                A_inv = zeros(n,n);
                A_inv(:,1) = X_cur;

                for i=2:n
                    B_cur = (Q(i,:))';
                    X_cur = Lib1.Back_substitution(R,B_cur);
                    A_inv(:,i) = X_cur;
                end
            end
        end






        % +++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
        % Функция для нахождения QR-разложения матрицы A
        function [Q, R] = QR_factorization(A, Eps)

            % Находим размер матрицы A
            n = length(A);

            % T - ортогональная матрица
            T = eye(n,n);

            % Реализуем метод QR-разложения
            for i=1:n-1
                for j=i+1:n
                    % Находим знаменатель
                    sqr = sqrt((A(i,i))^2 + (A(j,i))^2);
                    % Если знаменатель слишком мал, то пропускаем ход
                    if sqr<Eps
                        continue
                    end

                    % Находим коэффициенты C и S

                    C = A(i,i)/sqr;
                    S = A(j,i)/sqr;

                    % Цикл для реализации произведения матриц: A = T_cur*A
                    % и T = T_cur*T (цикл нужен для оптимизации процесса, 
                    % поскольку многие переменные остаются неизмененными)
                    for k=1:n
                        buf = T(i,k);
                        T(i,k) = C*buf + S*T(j,k);
                        T(j,k) = -S*buf + C*T(j,k);
                    end

                    for k=i:n
                        buf = A(i,k);
                        A(i,k) = C*buf + S*A(j,k);
                        A(j,k) = -S*buf + C*A(j,k);
                    end
                end
            end

            % Находим матрицы Q и R
            Q = T';
            R = A;
        end






        % +++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
        % Функция нахождения решения СЛАУ методом QR-разложения
        function [X, Q, R, matrix_is_singular] = QR_factorization_method_for_solving_linear_systems(A, B, Eps)

            % Логическая переменная, отвечающая за вырожденность матрицы
            matrix_is_singular = false;

            % Находим длину вектора B
            n = length(B);

            % Задаем вектор решения СЛАУ (пока что нулевой вектор)
            X = zeros(n,1);

            % Находим QR-разложение матрицы A
            [Q, R] = Lib1.QR_factorization(A, Eps);

            % Проверяем матрицу R на вырожденность
            if abs(R(n,n)) >= Eps

                % Находим новый в-р B
                B_new = Q'*B;

                % Если матрица R невырождена, решаем простую систему 
                % RX = B_new используя обратный ход метода Гаусса
                X = Lib1.Back_substitution(R, B_new);

            else
                % Если матрица вырождена, то придаем логической переменной 
                % matrix_is_singular соответствующее значение
                matrix_is_singular = true;
            end
        end






        % +++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
        % Функция для нахождения нормы матрицы ||A||_1
        function norm = norm_m_1(A)
            n = length(A);
            M = 0;
            for j=1:n
                Sum = 0;
                for i = 1:n
                    Sum = Sum + abs(A(i,j));
                end
                if Sum > M
                    M = Sum;
                end
            end
            norm = M;
        end







        % +++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
        % Функция для нахождения нормы матрицы ||A||_inf
        function norm = norm_m_inf(A)
            n = length(A);
            M = 0;
            for i=1:n
                Sum = 0;
                for j = 1:n
                    Sum = Sum + abs(A(i,j));
                end
                if Sum > M
                    M = Sum;
                end
            end
            norm = M;
        end







        % +++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
        % Функция для нахождения нормы вектора ||X||_1
        function norm = norm_v_1(X)
            n = length(X);
            norm = 0;
            for i=1:n
                norm = norm + abs(X(i));
            end
        end







        % +++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
        % Функция для нахождения нормы вектора ||X||_inf
        function norm = norm_v_inf(X)
            n = length(X);
            M = 0;
            for i=1:n
                if abs(X(i)) > M
                    M = abs(X(i));
                end
            end
            norm = M;
        end







        % +++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
        % Функция для нахождения суммы двух матриц
        function C = Plus(A, B)
            szA = size(A);
            szB = size(B);
            m1 = szA(1);
            n1 = szA(2);
            m2 = szB(1);
            n2 = szB(2);
            if ((n1 == n2) && (m1 == m2))
                C = zeros(m1, n1);
                for i = 1:m1
                    for j = 1:n1
                        C(i,j) = A(i,j) + B(i,j);
                    end
                end
            end
        end






        % +++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
        % Функция для нахождения разности двух матриц
        function C = Minus(A, B)
            szA = size(A);
            szB = size(B);
            m1 = szA(1);
            n1 = szA(2);
            m2 = szB(1);
            n2 = szB(2);
            if ((n1 == n2) && (m1 == m2))
                C = zeros(m1, n1);
                for i = 1:m1
                    for j = 1:n1
                        C(i,j) = A(i,j) - B(i,j);
                    end
                end
            end
        end






        % +++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
        % Функция для нахождения произведения двух матриц
        function C = Multiply(A, B)
            szA = size(A);
            szB = size(B);
            m1 = szA(1);
            n1 = szA(2);
            m2 = szB(1);
            n2 = szB(2);
            C = zeros(m1, n2);
            if n1 == m2
                for i = 1:m1
                    for j = 1:n2
                        for k = 1:m2
                            C(i,j) = C(i,j) + A(i,k)*B(k,j);
                        end
                    end
                end
            end
        end

    end
end