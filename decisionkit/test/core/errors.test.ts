/**
 * The normalized error model: DecisionError fields and serialisation, the
 * AllTargetsFailedError summary, HTTP status mapping and the conversion of
 * arbitrary thrown values.
 */
import { describe, expect, it } from 'vitest';
import {
  AllTargetsFailedError,
  DecisionError,
  codeForStatus,
  isAbortError,
  isDecisionError,
  reclassify,
  toDecisionError,
  type AttemptRecord,
} from '../../src/core/errors.js';
import { makeAbortError, makeTimeoutError } from '../../src/core/runtime.js';

const err = (code: DecisionError['code'], message: string = code) => new DecisionError({ code, message });

const attempt = (target: string, n: number, error?: DecisionError, extra: Partial<AttemptRecord> = {}): AttemptRecord => ({
  target,
  provider: target,
  model: 'm',
  attempt: n,
  durationMs: 1,
  ...(error && { error }),
  ...extra,
});

describe('DecisionError', () => {
  it('is an Error named DecisionError with an empty attempt trail', () => {
    const error = err('server', 'boom');
    expect(error).toBeInstanceOf(Error);
    expect(error.name).toBe('DecisionError');
    expect(error.message).toBe('boom');
    expect(error.attempts).toEqual([]);
    expect(String(error)).toBe('DecisionError: boom');
  });

  it('sets `cause` only when one is given', () => {
    const root = new Error('root');
    expect(new DecisionError({ code: 'network', message: 'x', cause: root }).cause).toBe(root);
    expect('cause' in err('network')).toBe(false);
  });

  it('derives retryability from the code unless overridden', () => {
    expect(err('rate_limited').retryable).toBe(true);
    expect(err('invalid_request').retryable).toBe(false);
    expect(new DecisionError({ code: 'server', message: 'x', retryable: false }).retryable).toBe(false);
  });

  it('serialises to a compact JSON object without the raw body or an empty trail', () => {
    const error = new DecisionError({
      code: 'rate_limited',
      message: 'slow down',
      status: 429,
      provider: 'gemini',
      model: 'g-1',
      retryAfterMs: 1500,
      requestId: 'req-1',
      providerCode: 'RESOURCE_EXHAUSTED',
      body: { secret: 'raw body' },
    });
    const json = error.toJSON();
    expect(json).toStrictEqual({
      name: 'DecisionError',
      code: 'rate_limited',
      message: 'slow down',
      retryable: true,
      status: 429,
      provider: 'gemini',
      model: 'g-1',
      retryAfterMs: 1500,
      requestId: 'req-1',
      providerCode: 'RESOURCE_EXHAUSTED',
    });
    expect(JSON.parse(JSON.stringify(error))).not.toHaveProperty('attempts');
  });
});

describe('AllTargetsFailedError', () => {
  it('summarises every attempt in its message, in order', () => {
    const error = new AllTargetsFailedError([
      attempt('gemini', 1, err('server', 'HTTP 500')),
      attempt('gemini', 2, err('timeout', 'too slow')),
      attempt('local', 1, undefined, { escalated: true }),
    ]);
    expect(error.message).toBe('All targets failed: gemini#1 server: HTTP 500; gemini#2 timeout: too slow; local#1 ok');
  });

  it('accepts a custom message', () => {
    expect(new AllTargetsFailedError([attempt('a', 1, err('server'))], 'nothing worked').message).toBe('nothing worked');
  });

  it('is a non-retryable all_targets_failed DecisionError with its own name', () => {
    const error = new AllTargetsFailedError([attempt('a', 1, err('overloaded'))]);
    expect(error).toBeInstanceOf(DecisionError);
    expect(error).toMatchObject({ name: 'AllTargetsFailedError', code: 'all_targets_failed', retryable: false });
    expect(error.toJSON().name).toBe('AllTargetsFailedError');
  });

  it('uses the most recent failure as `cause` and `lastError`', () => {
    const first = err('server', 'first');
    const last = err('timeout', 'last');
    const error = new AllTargetsFailedError([attempt('a', 1, first), attempt('b', 1, last), attempt('c', 1)]);
    expect(error.cause).toBe(last);
    expect(error.lastError).toBe(last);
  });

  it('prefers an attempt that reached a provider over a later skip', () => {
    const real = err('authentication', 'bad key');
    const skip = err('circuit_open', 'open');
    const error = new AllTargetsFailedError([attempt('a', 1, real), attempt('b', 1, skip, { skipped: true })]);
    expect(error.lastError).toBe(real);
    expect(error.cause).toBe(real);
    // With nothing tried, the most recent skip is all there is.
    const skipsOnly = new AllTargetsFailedError([attempt('a', 1, err('unsupported'), { skipped: true }), attempt('b', 1, skip, { skipped: true })]);
    expect(skipsOnly.lastError).toBe(skip);
  });

  it('prefers a cancelled attempt over a later skip, and a real failure over both', () => {
    const cancelled = err('aborted', 'hedge cancelled');
    const skip = err('disabled', 'off');
    expect(new AllTargetsFailedError([attempt('a', 1, cancelled), attempt('b', 0, skip, { skipped: true })]).lastError).toBe(cancelled);
    const real = err('server', 'HTTP 500');
    expect(
      new AllTargetsFailedError([attempt('a', 1, real), attempt('b', 1, cancelled), attempt('c', 0, skip, { skipped: true })]).lastError,
    ).toBe(real);
  });

  it('has no lastError or cause when no attempt recorded an error', () => {
    const error = new AllTargetsFailedError([attempt('a', 1)]);
    expect(error.lastError).toBeUndefined();
    expect('cause' in error).toBe(false);
    expect(new AllTargetsFailedError([]).lastError).toBeUndefined();
  });

  it('hasCode tells whether any attempt failed with a code, ignoring successful attempts', () => {
    const error = new AllTargetsFailedError([attempt('a', 1), attempt('b', 1, err('circuit_open'), { skipped: true }), attempt('c', 1, err('server'))]);
    expect(error.hasCode('circuit_open')).toBe(true);
    expect(error.hasCode('server')).toBe(true);
    expect(error.hasCode('authentication')).toBe(false);
  });

  it('serialises a flat attempt trail with only code and message of each error', () => {
    const json = new AllTargetsFailedError([attempt('a', 1, err('server', 'boom')), attempt('b', 1)]).toJSON();
    expect(json.attempts).toStrictEqual([
      { target: 'a', provider: 'a', model: 'm', attempt: 1, durationMs: 1, error: { code: 'server', message: 'boom' } },
      { target: 'b', provider: 'b', model: 'm', attempt: 1, durationMs: 1 },
    ]);
  });
});

describe('isDecisionError', () => {
  it('recognises DecisionErrors and subclasses only', () => {
    expect(isDecisionError(err('server'))).toBe(true);
    expect(isDecisionError(new AllTargetsFailedError([]))).toBe(true);
    expect(isDecisionError(new Error('x'))).toBe(false);
    expect(isDecisionError({ code: 'server', message: 'x' })).toBe(false);
  });
});

describe('codeForStatus', () => {
  it.each([
    [400, 'invalid_request'],
    [413, 'invalid_request'],
    [422, 'invalid_request'],
    [401, 'authentication'],
    [402, 'quota_exceeded'],
    [403, 'permission'],
    [404, 'not_found'],
    [408, 'timeout'],
    [504, 'timeout'],
    [409, 'server'],
    [429, 'rate_limited'],
    [503, 'overloaded'],
    [529, 'overloaded'],
    [500, 'server'],
    [501, 'unsupported'],
    [502, 'server'],
    [599, 'server'],
    [405, 'invalid_request'],
    [418, 'invalid_request'],
    [499, 'invalid_request'],
  ] as const)('%d → %s', (status, code) => {
    expect(codeForStatus(status)).toBe(code);
  });
});

describe('toDecisionError', () => {
  it('returns DecisionErrors unchanged', () => {
    const original = err('quota_exceeded');
    expect(toDecisionError(original, { provider: 'other' })).toBe(original);
  });

  it('turns aborts into `aborted`, with context and the original as cause', () => {
    const abort = makeAbortError();
    const error = toDecisionError(abort, { provider: 'gemini', model: 'g-1' });
    expect(error).toMatchObject({ code: 'aborted', message: 'The operation was aborted', provider: 'gemini', model: 'g-1', retryable: false });
    expect(error.cause).toBe(abort);
  });

  it('turns anything else into a retryable `network` error carrying its message', () => {
    const failure = new TypeError('fetch failed');
    const error = toDecisionError(failure, { provider: 'jev', model: 'jev-1' });
    expect(error).toMatchObject({ code: 'network', message: 'fetch failed', provider: 'jev', model: 'jev-1', retryable: true });
    expect(error.cause).toBe(failure);
    expect(toDecisionError('socket closed')).toMatchObject({ code: 'network', message: 'socket closed', provider: undefined });
  });
});

describe('isAbortError', () => {
  it('matches errors named AbortError or TimeoutError, whatever their class', () => {
    expect(isAbortError(makeAbortError())).toBe(true);
    expect(isAbortError(makeTimeoutError('late'))).toBe(true);
    expect(isAbortError(new DOMException('x', 'AbortError'))).toBe(true);
    expect(isAbortError(new DOMException('x', 'TimeoutError'))).toBe(true);
    expect(isAbortError({ name: 'AbortError' })).toBe(true);
  });

  it('rejects other errors and non-objects', () => {
    expect(isAbortError(new Error('AbortError'))).toBe(false);
    expect(isAbortError({ message: 'AbortError' })).toBe(false);
    expect(isAbortError('AbortError')).toBe(false);
    expect(isAbortError(null)).toBe(false);
    expect(isAbortError(undefined)).toBe(false);
  });
});

describe('reclassify', () => {
  const cause = new Error('root');
  const original = new DecisionError({
    code: 'server',
    message: 'boom',
    status: 501,
    provider: 'p',
    model: 'm',
    retryAfterMs: 1200,
    requestId: 'req-1',
    providerCode: 'NOT_IMPLEMENTED',
    body: { error: 'x' },
    cause,
  });

  it('changes the code, re-derives retryable from it, and keeps every other field', () => {
    const e = reclassify(original, { code: 'unsupported' });
    expect(e).not.toBe(original);
    expect(e).toMatchObject({
      code: 'unsupported',
      retryable: false,
      message: 'boom',
      status: 501,
      provider: 'p',
      model: 'm',
      retryAfterMs: 1200,
      requestId: 'req-1',
      providerCode: 'NOT_IMPLEMENTED',
      body: { error: 'x' },
    });
    expect(e.cause).toBe(cause);
    expect(reclassify(new DecisionError({ code: 'invalid_request', message: 'q' }), { code: 'rate_limited' }).retryable).toBe(true);
  });

  it('changes only retryable when no code is given, and an explicit retryable wins over the code', () => {
    expect(reclassify(original, { retryable: false })).toMatchObject({ code: 'server', retryable: false });
    expect(reclassify(original, { code: 'timeout', retryable: false })).toMatchObject({ code: 'timeout', retryable: false });
    const notRetryable = new DecisionError({ code: 'server', message: 'x', retryable: false });
    expect(reclassify(notRetryable, {}).retryable).toBe(false);
  });
});
