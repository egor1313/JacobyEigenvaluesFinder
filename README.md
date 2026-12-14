# Eigenvalues Finder

Задача 3. Mетод вращений Якоби с циклическим выбором элемента.

## Сборка

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build
```

## Запуск

```bash
./build/eigenvalues_finder n m eps k [filename]
```

- `n` — размер матрицы.
- `m` — максимальное число выводимых строк и столбцов. При `m = 0` значения не печатаются.
- `eps` — относительная точность.
- `k` — номер формулы из условия от 1 до 4 или 0 для чтения из файла.
- `filename` — путь к файлу с `n × n` числами по строкам. Указывается только при `k = 0`.

```bash
./build/eigenvalues_finder 4 4 1e-15 2
.build/eigenvalues_finder 4 4 1e-15 0 examples/matrix4.txt
```

