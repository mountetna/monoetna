import React, {
  useCallback,
  useEffect,
  useState,
  useContext,
  useMemo
} from 'react';

import {VulcanContext} from '../../contexts/vulcan_context';
import {WorkspaceProvider} from '../../contexts/workspace_context';
import InputFeed from './input_feed';
import OutputFeed from './output_feed';
import StepsList from './steps_list';

import WorkspaceBreadcrumb from './workspace_breadcrumb';
import WorkspaceManagerControls from './workspace_manager_controls';
import {makeStyles} from '@material-ui/core/styles';

const useStyles = makeStyles((theme) => ({
  session_manager: {
    flex: 1,
    display: 'flex',
    flexDirection: 'column',
    height: '100%'
  },
  session_header: {
    display: 'flex',
    justifyContent: 'center',
    alignItems: 'center',
    borderBottom: '1px solid red',
    flex: '0 0 40px',
    padding: '5px'
  },
  session_feed_container: {
    display: 'flex',
    height: 'calc(100% - 39px)'
  }
}));

const WorkspaceManager = ({workspaceId}) => {
  const [saving, setSaving] = useState(false);
  
  const {state: { projectName, workflows, workspaces} } = useContext(VulcanContext);

  const workspace = workspaces.find( s => s.workspace_id == workspaceId );

  const workflow = workflows.find( f => f.id == workspace?.workflow_id);

  const classes = useStyles();

  if (!workflow || !workspace) return <div>No such workspace {workspaceId}</div>;

  return (
    <WorkspaceProvider projectName={ projectName} workspace={workspace} workflow={workflow}>
      <div className={ classes.session_manager }>
        <div className={ classes.session_header }>
          <WorkspaceBreadcrumb/>
          <WorkspaceManagerControls/>
        </div>
        <div className={ classes.session_feed_container }>
          <OutputFeed/>
          <StepsList/>
        </div>
      </div>
    </WorkspaceProvider>
  );
}

export default WorkspaceManager;
