import React, {createContext, useRef, useState, useCallback} from 'react';
import {getWorkflows, getWorkspaces} from './api';
import {useActionInvoker} from 'etna-js/hooks/useActionInvoker';
import {showMessages, dismissMessages} from 'etna-js/actions/message_actions';

export const VulcanContext = createContext({});
export type VulcanContext = typeof VulcanContext;
export type ProviderProps = {
  params?: {},
  children: any
};

export const VulcanProvider = (props: ProviderProps) => {
  const [ workflows, setWorkflows ] = useState([]);
  const [ workspaces, setWorkspaces ] = useState([]);

  const invoke = useActionInvoker();

  const showError = (e: any, dismissOld: boolean = false) => {
    if (dismissOld) invoke(dismissMessages());
    if (!(e instanceof Array)) {
      e = [`${e}`];
    }
    console.error(e);
    showMessages(e);
  };

  const showErrors = <T>(work: Promise<T>, additional: (e: any) => void = (e) => {}): Promise<T> => {
    work.catch((e) => {
      if (!(e instanceof Array)) {
        e = [`${e}`];
      }

      console.error(e);
      invoke(showMessages(e));
      additional(e);
    });

    return work;
  };

  const projectName = props.params.project_name;

  const loadWorkspaces = async () => {
    console.log("Getting "+projectName);
    const { workspaces } = await getWorkspaces(projectName);
    const { workflows } = await getWorkflows(projectName);
    setWorkflows(workflows);
    setWorkspaces(workspaces);
  }

  React.useEffect(
    () => {
      loadWorkspaces();
    }, [projectName]
  );

  return (<VulcanContext.Provider value={{
    state: {
      projectName,
      workflows,
      workspaces,
    },
    loadWorkspaces,
    showErrors,
    showError
  }}>
    {props.children}
  </VulcanContext.Provider>);
};
