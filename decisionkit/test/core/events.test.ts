/**
 * Hook dispatch: every subscriber that implements a hook gets the event;
 * failures in instrumentation never reach the request path.
 */
import { describe, expect, it, vi } from 'vitest';
import { emit, type DecisionHooks, type FailureEvent } from '../../src/core/events.js';

describe('emit', () => {
  const event = { requestId: 'r1' } as unknown as FailureEvent;

  it('calls the hook on every subscriber that has it, as a method', () => {
    const seen: unknown[] = [];
    const recorder = {
      label: 'recorder',
      onFailure(this: { label: string }, e: FailureEvent) {
        seen.push([this.label, e]);
      },
    };
    emit([recorder, {}, recorder], 'onFailure', event);
    expect(seen).toEqual([
      ['recorder', event],
      ['recorder', event],
    ]);
  });

  it('reports only real hook exceptions to the error handler and keeps going', () => {
    const boom = new Error('broken metrics');
    const after = vi.fn();
    const onError = vi.fn();
    const hooks: DecisionHooks[] = [
      { onSuccess: () => {} }, // no onFailure: skipped silently
      {
        onFailure: () => {
          throw boom;
        },
      },
      { onFailure: after },
    ];
    emit(hooks, 'onFailure', event, onError);
    expect(onError).toHaveBeenCalledTimes(1);
    expect(onError).toHaveBeenCalledWith(boom, 'onFailure');
    expect(after).toHaveBeenCalledWith(event);
  });

  it('swallows a throwing error handler too', () => {
    const hooks: DecisionHooks[] = [
      {
        onFailure: () => {
          throw new Error('hook');
        },
      },
    ];
    expect(() =>
      emit(hooks, 'onFailure', event, () => {
        throw new Error('handler');
      }),
    ).not.toThrow();
  });
});
