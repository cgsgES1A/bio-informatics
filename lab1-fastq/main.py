def task1(filename):
    """
    Реализация первого задания: парсинг формата .fastq, исследование прочтений
    Результатом работы является вывод статистики
    :param filename: имя файла с данными для анализа
    :return: None
    """
    L = [] # массив для всех прочтений
    with open(filename, "r") as f:
        while f.readline():
            L.append(len(f.readline().strip()))
            for _ in range(2):
                f.readline()
    if len(L) == 0:
        return

    print("Общее число прочтений в файле равно", len(L))
    print("Минимальная длина прочтения равна", min(L))
    print("Средняя длина прочтения равна", round(sum(L) / len(L)))
    print("Максимальная длина прочтения равна", max(L))


def task2(filename):
    """
    Реализация второго задания: рассчет GC-состава прочтений
    Результатом работы является вывод результата с точностью до 2 знаков после запятой
    :param filename: имя файла с данными для анализа
    :return: None
    """
    gc, cnt = 0, 0
    with open(filename) as f:
        for i, line in enumerate(f):
            if i % 4 == 1:
                s = line.strip()
                cnt += len(s)
                gc += s.count('G') + s.count('C')
    print(round((gc / cnt) * 100, 2))


def task3(filename):
    """
    Реализация третего задания: рассчет среднего значения качества по шкале Phred для позиции 10
    Результатом работы является целочисленный вывод результата
    :param filename: имя файла с данными для анализа
    :return: None
    """
    A = [] # массив для хранения прочтений для позиции 10
    with open(filename) as f:
        for i, line in enumerate(f):
            if i % 4 == 3:
                s = line.strip()
                if len(s) >= 10:
                    A.append(ord(s[9]) - 33)
    print(round(sum(A) / len(A)))


def task4(filename):
    """
    Реализация четвертого задания: реализация тримминга с заданными параметрами, сбор статистики
    Результатом работы является вывод статистики прочтений после тримминга, а также оставшихся прочтений
    :param filename: имя файла с данными для анализа
    :return: None
    """
    L = [] # массив для хранения прочтений
    window, q, rem_len = 5, 30, 60 # параметры ширина окна, качество (требуемые по заданию)
    trim_cnt, rem_cnt = 0, 0

    with open(filename) as f:
        while f.readline():
            for _ in range(2):
                f.readline()
            qual = f.readline().strip()
            phred = [ord(c) - 33 for c in qual]
            cut = len(qual)

            if len(qual) < window:
                trim_cnt += 1
                continue
            cur = sum(phred[:window])
            if cur <= q * window:
                trim_cnt += 1
                continue

            for i in range(len(qual) - window):
                cur += phred[i + window] - phred[i]
                if cur <= q * window:
                    cut = i + window
                    break

            while cut > 1 and phred[cut - 1] < q:
                cut -= 1
            if cut < 1:
                trim_cnt += 1
                continue
            if cut >= rem_len:
                rem_cnt += 1
            L.append(cut)

    print("Cколько прочтений подверглось триммингу?", trim_cnt)
    print("Минимальная длина равна", min(L))
    print("Средняя длина равна", round(sum(L) / len(L)))
    print("Максимальная длина равна", max(L))
    print("Оставшееся число прочтений", rem_cnt)


if __name__ == "__main__":
    task1("reads.fastq")
    task2("reads.fastq")
    task3("reads.fastq")
    task4("reads.fastq")
