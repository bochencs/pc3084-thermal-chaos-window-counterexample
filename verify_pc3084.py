"""PC-003084: exact coefficients, full spin traces, sector sum and scalar windows."""
import math
from decimal import Decimal, localcontext
from fractions import Fraction

import numpy as np


def cheb(degree, arg):
    previous, current = 1, arg
    for _ in range(1, degree):
        previous, current = current, 2 * arg * current - previous
    return current


def taylor(degree, unit):
    coeff = [unit, degree * unit]
    for index in range(degree - 1):
        coeff.append(coeff[index] * (degree**2 + index**2) / ((index+1)*(index+2)))
    return coeff


def horner(coeff, arg):
    value = 0
    for entry in reversed(coeff):
        value = value * arg + entry
    return value


def polynomial(family, degree):
    if family == 1:
        scale = math.isqrt(degree)
        return [math.comb(degree, index)*(1-(-scale)**index) for index in range(degree+1)]
    shift = 1 + Fraction(1, 2*degree)
    previous, current = [1], [shift, -1]
    for _ in range(1, degree):
        updated = [2*shift*entry for entry in current] + [0]
        for index, entry in enumerate(current):
            updated[index+1] -= 2*entry
        for index, entry in enumerate(previous):
            updated[index] -= entry
        previous, current = current, updated
    assert current[0] == cheb(degree, shift)
    assert sum(map(abs, current)) == cheb(degree, shift+1) <= 6**degree
    return [entry - correction/current[0] for entry, correction in
            zip(taylor(degree, Fraction(1)), current)]


def modes(family, degree, normalization):
    coeff = polynomial(family, degree)
    assert coeff[0] == 0
    spectrum = [Fraction(0)] * (2*degree+1)
    for power, entry in enumerate(coeff):
        for index in range(power+1):
            spectrum[degree+power-2*index] += entry * Fraction(math.comb(power, index), 2**power)
    assert sum(spectrum) == sum(coeff)
    assert sum(entry*(-1)**(((index-degree) % 4)//2) for index, entry in enumerate(spectrum)
               if (index-degree) % 2 == 0) == 0
    assert spectrum == spectrum[::-1]
    assert sum(abs(entry) for entry in spectrum)**2 <= 4*normalization
    frequencies = np.arange(-degree, degree+1)
    values = np.array(spectrum, float)*1j**frequencies/(2*math.sqrt(normalization))
    assert abs(values.sum()) < 1e-14
    amp = np.sqrt(abs(values))
    pad = math.sqrt(1-sum(abs(values)))
    first = np.r_[amp, pad, 0]
    second = np.r_[np.divide(values, amp, out=np.zeros_like(values), where=amp>0), 0, pad]
    return np.r_[frequencies/degree, 0, 0], first, second


def hopping(energy, first, second):
    basis = [first, second]
    for vector in basis:
        residual = (energy*vector).astype(complex)
        for _ in range(2):
            for old in basis:
                residual -= np.vdot(old, residual)*old
        if np.linalg.norm(residual) > 1e-12:
            basis.append(residual/np.linalg.norm(residual))
    columns = np.stack(basis, axis=1)
    matrix = columns.conj().T @ (energy[:, None]*columns)
    assert np.linalg.norm(energy[:, None]*columns-columns@matrix) < 1e-11
    assert np.linalg.norm(np.triu(matrix, 3)) < 1e-11
    return matrix


def direct(family, degree, size, normalization):
    matrix = hopping(*modes(family, degree, normalization))
    pauli = dict(I=np.eye(2), X=np.array([[0, 1], [1, 0]]),
                 Y=np.array([[0, -1j], [1j, 0]]), Z=np.diag([1, -1]))

    def word(start, letters):
        result = np.ones((1, 1))
        for letter in ('I'*start + letters).ljust(size, 'I'):
            result = np.kron(result, pauli[letter])
        return result

    identity = word(0, 'I')
    ham = identity.astype(complex)/4
    for row in range(size):
        for col in range(row+1, size):
            ham += word(row, 'Z'+'I'*(col-row-1)+'Z')/(2*size)
    for row in range(len(matrix)):
        ham += matrix[row, row].real*(identity-word(row, 'Z'))/2
        for col in range(row+1, min(row+3, len(matrix))):
            middle = 'Z'*(col-row-1)
            entry = matrix[row, col]
            ham += entry.real/2*(word(row, 'X'+middle+'X')+word(row, 'Y'+middle+'Y'))
            ham += entry.imag/2*(word(row, 'Y'+middle+'X')-word(row, 'X'+middle+'Y'))
    levels, vectors = np.linalg.eigh(ham)
    weights = np.exp(-4*(levels-levels.min()))
    roots = np.sqrt(weights/weights.sum())

    def rotate(operator):
        return vectors.conj().T @ operator @ vectors

    def thermal(operator):
        return roots @ (abs(operator)**2) @ roots

    factor = thermal(rotate(word(0, 'ZX')))
    assert math.exp(-6) <= factor <= 1+1e-13
    probe, parity = rotate(word(0, 'X')), rotate(word(1, 'Z'))
    worst = 0
    for time in [-1.1, 0, .37, 1, 1.4, 2.3, math.pi*degree, 4.7, 6.1]:
        evolved = probe*np.exp(1j*time*(levels[:, None]-levels))
        measured = thermal(evolved@parity-parity@evolved)
        arg = math.sin(time/degree)
        if family == 1:
            value = 2*arg
        else:
            shift = 1+1/(2*degree)
            value = horner(taylor(degree, 1.), arg)-cheb(degree, shift-arg)/cheb(degree, shift)
        predicted = factor*value**2/normalization
        worst = max(worst, abs(measured-predicted))
    assert worst < 1e-12 and worst*normalization < 1e-9
    print('ED family, degree, spins, normalization, max absolute error:',
          family, degree, size, normalization, float(worst))


def sector():
    size = 3**8
    energy, first, second = modes(1, 4, size)
    count = len(energy)
    spectators = size-count
    numbers = np.arange(spectators+1)
    logs = np.array([-math.lgamma(num+1)-math.lgamma(spectators-num+1) for num in numbers])
    degeneracy = np.exp(logs-logs.max())
    roots = np.exp(-2*(numbers[None, :]+np.arange(count+1)[:, None]-size/2)**2/size)
    diag = roots**2 @ degeneracy
    cross = (roots[:-1]*roots[1:]) @ degeneracy
    states = np.arange(2**count)
    bits = (states[:, None] >> np.arange(count)) & 1
    occupied = bits.sum(axis=1)
    amplitude = np.exp(-2*(bits @ energy))
    partition = amplitude**2 @ diag[occupied]
    factor = 0
    for mode in range(count):
        empty = states[bits[:, mode] == 0]
        factor += 2*abs(second[mode])**2 * ((amplitude[empty]*amplitude[empty+2**mode]) @ cross[occupied[empty]])/partition
    transfer = np.vdot(first, np.exp(-1j*energy)*second)
    assert abs(factor-0.8963677559177952) < 1e-11
    assert abs(2*math.sqrt(size)*transfer-horner(polynomial(1, 4), math.sin(.25))) < 1e-12
    print('sector R, C(1):', float(factor), float(4*factor*abs(transfer)**2))


def sine(angle):
    term = total = angle
    for index in range(1, 40):
        term *= -angle**2/((2*index)*(2*index+1))
        total += term
    return total


def window(family, parameter):
    with localcontext() as context:
        context.prec = 110
        scale = Decimal(parameter)
        if family == 1:
            degree = parameter**2
            end = scale.sqrt()
            bound = 4/scale+2*(-scale/2).exp()
        else:
            degree = parameter
            end = scale/8
            shift = 1+1/(2*scale)
            denom = cheb(degree, shift)
            coeff = taylor(degree, Decimal(1))
            assert min(coeff) > 0 and denom >= (scale/2).sqrt().exp()/2
            assert sum(coeff) < 6**degree and cheb(degree, shift+1) < 6**degree
            tail = Decimal('.423')**degree/4
            delta = (tail+1/denom)/Decimal(1).exp()
            bound = delta*(2+delta)
        worst = Decimal(0)
        for step in range(1001 if end > 1 else 1):
            time = 1+(end-1)*step/1000
            arg = sine(time/degree)
            target = time.exp()
            if family == 1:
                value = (1+arg)**degree-(1-scale*arg)**degree
                assert (-2/scale).exp()-(-scale/2).exp() <= value/target <= 1
            else:
                approx = horner(coeff, arg)
                correction = cheb(degree, shift-arg)
                assert 1/(2*scale) <= arg <= Decimal(1)/8 and abs(correction) <= 1
                assert -Decimal('1e-95') <= target-approx <= tail
                value = approx-correction/denom
            worst = max(worst, abs((value/target)**2-1))
        assert 0 < worst <= bound
        print('window family, parameter, max sampled relative error:', family, parameter, f'{worst:.12E}')


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Run without optimization to enable assertions')
    for spins in range(5, 9):
        direct(1, 1, spins, spins)
    for order, spins in [(1, 5), (2, 8), (3, 9)]:
        direct(2, order, spins, spins if order < 3 else math.ceil(math.exp(18)))
    sector()
    for parameter in (16, 256, 4096):
        window(1, parameter)
    for parameter in (8, 16, 32, 64, 128):
        window(2, parameter)
