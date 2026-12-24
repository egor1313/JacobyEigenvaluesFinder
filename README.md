# Eigenvalues Finder

Поиск собственных значений вещественной симметричной матрицы методом вращений Якоби с циклическим выбором элемента. Паралельная реализация

## Сборка

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build
```

## Запуск

```
./build/eigenvalues_finder n m eps k threads [filename]
```

```bash
./build/eigenvalues_finder 4 4 1e-15 2 2
./build/eigenvalues_finder 4 4 1e-15 0 2 examples/matrix4.txt
```

