# Eigenvalues Finder

Mетод вращений Якоби с циклическим выбором элемента.

## Сборка

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build
```

## Запуск

```bash
./build/eigenvalues_finder n m eps k [filename]
```

```bash
./build/eigenvalues_finder 4 4 1e-15 2
.build/eigenvalues_finder 4 4 1e-15 0 examples/matrix4.txt
```

