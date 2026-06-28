import os

# Словарь атомных номеров для всех элементов, которые могут встретиться
ATOMIC_NUMBERS = {
    'H': 1, 'He': 2,
    'L': 3, 'Be': 4, 'B': 5, 'C': 6, 'N': 7, 'O': 8, 'F': 9, 'Ne': 10,
    'Na': 11, 'Mg': 12, 'Al': 13, 'Si': 14, 'P': 15, 'S': 16, 'Cl': 17, 'Ar': 18,
    'K': 19, 'Ca': 20, 'Sc': 21, 'Ti': 22, 'V': 23, 'Cr': 24, 'Mn': 25, 'Fe': 26,
    'Co': 27, 'Ni': 28, 'Cu': 29, 'Zn': 30, 'Ga': 31, 'Ge': 32, 'As': 33, 'Se': 34,
    'Br': 35, 'Kr': 36,
    # При необходимости можно добавить другие элементы
}

def compute_multiplicity_for_xyz_files(max_index, folder_path, charge=0):
    """
    Вычисляет мультиплетность (2S+1) для всех XYZ-файлов в папке.
    
    Параметры:
    - max_index: int, максимальный индекс файла (включительно).
    - folder_path: str, путь к папке с файлами вида '0_complex.xyz', ..., 'N_complex.xyz'.
    - charge: int, суммарный заряд системы (по умолчанию 0). 
              Влияет на число электронов: N_el = sum(Z) - charge.
    
    Возвращает:
    - list of dict: каждый словарь содержит:
        'file': имя файла,
        'total_electrons': суммарное число электронов,
        'multiplicity': мультиплетность (1 для чётного числа электронов, 2 для нечётного)
    """
    results = []
    for idx in range(0, max_index + 1):
        filename = f"{idx}_complex.xyz"
        filepath = os.path.join(folder_path, filename)
        if not os.path.isfile(filepath):
            print(f"Предупреждение: файл {filepath} не найден, пропускаем")
            continue
        
        # Читаем файл и суммируем атомные номера
        total_z = 0
        with open(filepath, 'r') as f:
            lines = f.readlines()
            if len(lines) < 2:
                print(f"Предупреждение: {filename} слишком короткий, пропускаем")
                continue
            # Первая строка – количество атомов (можно проверить, но не обязательно)
            try:
                num_atoms = int(lines[0].strip())
            except:
                num_atoms = 0
            # Вторая строка – комментарий (пропускаем)
            for line in lines[2:2+num_atoms]:
                parts = line.strip().split()
                if not parts:
                    continue
                symbol = parts[0]
                # Некоторые форматы могут содержать числа в начале, но для XYZ первый столбец - символ
                # Очистим от возможных цифр (например, "C" или "C1" - но лучше просто взять первые буквы)
                element = ''.join([ch for ch in symbol if not ch.isdigit()])  # убираем цифры
                if element in ATOMIC_NUMBERS:
                    total_z += ATOMIC_NUMBERS[element]
                else:
                    print(f"Предупреждение: неизвестный элемент '{element}' в файле {filename}, пропускаем атом")
        
        if total_z == 0:
            print(f"Предупреждение: в {filename} не найдено атомов с известными Z, пропускаем")
            continue
        
        # Число электронов с учётом заряда
        n_electrons = total_z - charge
        # Мультиплетность: 1 для чётного числа электронов (синглет), 2 для нечётного (дублет)
        # Для систем с открытой оболочкой с более высоким спином потребовалось бы дополнительное правило,
        # но для большинства органических молекул это правило работает.
        multiplicity = 1 if (n_electrons % 2 == 0) else 2
        
        results.append({
            'file': filename,
            'total_electrons': n_electrons,
            'multiplicity': multiplicity
        })
    
    return results
